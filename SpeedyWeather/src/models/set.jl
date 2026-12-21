"""$(TYPEDSIGNATURES)
Sets a boundary condition fields for `model`. The input can be a function, `RingGrid`, `LowerTriangularMatrix`, 
or scalar as for other `set!` functions. If the keyword `add==true` the input is added to the exisiting 
field instead. Orography is smoothed in spectral space after setting it, controlled by the
NamedTuple `orography_smoothing` with any of the keys `enabled` (`false` to switch off), `power`,
`strength`, `fraction`, which default to those of `model.orography`,
e.g. `set!(model, orography = ..., orography_smoothing = (enabled = false,))`,
see `SpeedyWeather.orography_smoothing_parameters`."""
function set!(
        model::AbstractModel;
        orography = nothing,
        land_sea_mask = nothing,
        Δt = nothing,
        #TODO add vegetation?
        orography_smoothing::NamedTuple = (;),
        kwargs...
    )
    # orography also needs spectral transform for smoothing
    isnothing(orography) || set!(
        model.orography, orography, model.geometry, model.spectral_transform;
        orography_smoothing, kwargs...
    )

    isnothing(land_sea_mask) || set!(model.land_sea_mask, land_sea_mask, model.geometry; kwargs...)

    # time step, using the model's exact resolution factor so that a later initialize!(model)
    # (which recalculates Δt from Δt_at_T31) reproduces the requested time step
    isnothing(Δt) || set!(model.time_stepping, Δt, model)

    # components precomputed from the land-sea mask or the time step
    if !isnothing(land_sea_mask) || !isnothing(Δt)
        hasproperty(model, :ocean) && land_sea_mask_or_time_step_changed!(model.ocean, model)
    end
    return nothing
end
