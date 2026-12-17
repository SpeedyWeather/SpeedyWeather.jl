"""$(TYPEDSIGNATURES)
Sets a boundary condition fields for `model`. The input can be a function, `RingGrid`, `LowerTriangularMatrix`, 
or scalar as for other `set!` functions. If the keyword `add==true` the input is added to the exisiting 
field instead. Orography is smoothed after setting it, controlled by the keywords `smoothing`
(`false` to switch off), `smoothing_power`, `smoothing_strength`, `smoothing_fraction`
which default to those of `model.orography`, see `SpeedyWeather.smooth_orography!`."""
function set!(
        model::AbstractModel;
        orography = nothing,
        land_sea_mask = nothing,
        Δt = nothing,
        #TODO add vegetation?
        smoothing = nothing,
        smoothing_power = nothing,
        smoothing_strength = nothing,
        smoothing_fraction = nothing,
        kwargs...
    )
    # smoothing parameters only for orography, pass on only those that are specified
    smoothing_kwargs = (; smoothing, smoothing_power, smoothing_strength, smoothing_fraction)
    smoothing_kwargs = NamedTuple(k => v for (k, v) in pairs(smoothing_kwargs) if !isnothing(v))

    # orography also needs spectral transform for smoothing
    isnothing(orography) || set!(
        model.orography, orography, model.geometry, model.spectral_transform;
        smoothing_kwargs..., kwargs...
    )

    isnothing(land_sea_mask) || set!(model.land_sea_mask, land_sea_mask, model.geometry; kwargs...)

    # time step, using the model's exact resolution factor so that a later initialize!(model)
    # (which recalculates Δt from Δt_at_T31) reproduces the requested time step
    isnothing(Δt) || set!(model.time_stepping, Δt, model)
    return nothing
end
