# function barrier for all sea ice
@propagate_inbounds sea_ice_timestep!(vars::Variables, model::PrimitiveEquation) =
    timestep!(vars, model.sea_ice, model)

function variables(::AbstractSeaIce)
    return (
        # prescribed sea ice has no step dimension as its not time stepped, dynamic sea ice defines it with one
        PrognosticVariable(:sea_ice_concentration, GridXY(), namespace = :ocean, desc = "Sea ice concentration", units = "1"),
    )
end

function variables(::AbstractDynamicSeaIce, model::AbstractModel)
    nsteps = get_nsteps(model.time_stepping, :ocean)
    pg = nsteps.prognostic
    tg = nsteps.tendency
    return (
        PrognosticVariable(:sea_ice_concentration, OceanXYT(pg), namespace = :ocean, desc = "Sea ice concentration", units = "1"),
        TendencyVariable(:sea_ice_concentration, OceanXYT(tg), namespace = :ocean, desc = "Tendency of sea ice concentration", units = "1/s"),
    )
end

"""$(TYPEDSIGNATURES)
Check that the surface air temperature, at which the radiation lets sea ice emit (see `ocean_surface_emission`), is
computed before it is used: `:boundary_layer` has to come before `:radiation` in `model.parameterizations`, otherwise
the radiation would read the surface air temperature of the previous time step (or zeros in the first). Called when
the sea ice model is initialized. Models without one of the two parameterizations pass."""
function check_surface_air_temperature_order(model::AbstractModel)
    hasproperty(model, :parameterizations) || return nothing
    boundary_layer_index = findfirst(==(:boundary_layer), model.parameterizations)
    radiation_index = findfirst(==(:radiation), model.parameterizations)
    (isnothing(boundary_layer_index) || isnothing(radiation_index)) && return nothing
    boundary_layer_index < radiation_index || throw(
        ArgumentError(
            "With sea ice, :boundary_layer has to come before :radiation in model.parameterizations " *
                "(the radiation uses the surface air temperature for the sea ice emission), got $(model.parameterizations)"
        )
    )
    return nothing
end

export PrescribedSeaIce

"""Prescribed sea ice that declares the necessary allocations for the sea ice concentration,
but all dynamics are expected to be externally set. Used for coupling to external sea ice models."""
struct PrescribedSeaIce <: AbstractPrescribedSeaIce end
PrescribedSeaIce(::SpectralGrid) = PrescribedSeaIce() # added constructor, just to be consistent with call signatures
initialize!(::PrescribedSeaIce, model::AbstractModel) = check_surface_air_temperature_order(model)
initialize!(vars::Variables, ::PrescribedSeaIce, model) = nothing
timestep!(vars::Variables, ::PrescribedSeaIce, model) = nothing

export ThermodynamicSeaIce

"""Thermodynamic sea ice model using sea ice concentration as prognostic variable. Cooling of the
ocean below freezing grows sea ice, warming above freezing melts it. With an interactive ocean
(e.g. `SlabOcean`) the ocean pays and receives the latent heat, so that `SST - ℵ/freeze_rate`
changes only by the surface fluxes: all ice has the thickness `h = C/(ρᵢ L_f freeze_rate)`
(with `C` the heat capacity of the mixed layer, 1.37 m for a 50 m mixed layer), and
`C SST - ρᵢ L_f h ℵ` is conserved. Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct ThermodynamicSeaIce{NF} <: AbstractDynamicSeaIce
    "[OPTION] Freezing temperature of sea water [K]"
    @param freezing_temperature::NF = 273.15 - 1.8 (bounds = Positive,)

    "[OPTION] Melting rate of sea ice [m²/m²/s/K]"
    @param melt_rate::NF = 1.0e-7 (bounds = Nonnegative,)

    "[OPTION] Freezing rate of sea ice [m²/m²/K], also sets the latent heat of the ice: melting a concentration of 1 costs 1/freeze_rate [K] of sea surface temperature"
    @param freeze_rate::NF = 0.5 (bounds = Positive,)
end

ThermodynamicSeaIce(SG::SpectralGrid; kwargs...) = ThermodynamicSeaIce{SG.NF}(; kwargs...)

# immutable and adapted: a core component of the model, so the radiation can dispatch on it inside (GPU) kernels
Adapt.@adapt_structure ThermodynamicSeaIce

initialize!(::ThermodynamicSeaIce, model::AbstractModel) = check_surface_air_temperature_order(model)
initialize!(vars::Variables, sea_ice_model::ThermodynamicSeaIce, model::PrimitiveEquation) = nothing

function timestep!(vars::Variables, sea_ice_model::ThermodynamicSeaIce, model::PrimitiveEquation)
    # escape immediately if there is no sea surface temperature
    haskey(vars.prognostic.ocean, :sea_surface_temperature) || return nothing

    # an interactive ocean (with an SST tendency) pays the latent heat of the melting ice,
    # a prescribed ocean does not: use scratch array to write into the void
    interactive = haskey(vars.tendencies.ocean, :sea_surface_temperature)
    ts = time_stepper(model.time_stepping, :ocean)
    dsst = interactive ? get_tendency_step(vars.tendencies.ocean.sea_surface_temperature, ts, model.ocean) :
        vars.scratch.grid.a_2D

    # sea ice concentration written as \aleph yay!
    dℵ = get_tendency_step(vars.tendencies.ocean.sea_ice_concentration, ts, sea_ice_model)
    ℵ = get_prognostic_step(vars.prognostic.ocean.sea_ice_concentration, ts, sea_ice_model)
    sst = get_prognostic_step(vars.prognostic.ocean.sea_surface_temperature, ts, model.ocean)

    @boundscheck size(dsst) == size(dℵ) == size(ℵ) == size(sst) || throw(BoundsError())
    (; land_fraction) = model.land_sea_mask

    m = sea_ice_model.melt_rate             # melt rate [m²/m²/s/K]
    f = sea_ice_model.freeze_rate           # freeze rate [m²/m²/K]
    T_freeze = sea_ice_model.freezing_temperature
    parameters = (; m, f, T_freeze, interactive)

    launch!(
        architecture(dℵ), LinearWorkOrder, size(dℵ), sea_ice_kernel!,
        dℵ, dsst, ℵ, sst, land_fraction, parameters
    )
    return nothing
end

@kernel inbounds = true function sea_ice_kernel!(dℵ, dsst, ℵ, sst, land_fraction, parameters)
    ij = @index(Global, Linear)     # every grid point ij

    if land_fraction[ij] < 1        # at least partially ocean
        (; m, f, T_freeze, interactive) = parameters

        # melt existing ice as a relaxation term wrt to freezing, freezing below is an adjustment in filter!
        dT = sst[ij] - T_freeze                         # difference to freezing temperature
        melt = ifelse(ℵ[ij] > 0, m * max(dT, 0), zero(dT))
        dℵ[ij] = -melt                                  # sea ice tendency, melt if above freezing

        # the ocean pays the latent heat: melting a concentration of 1 costs 1/f Kelvin of SST
        if interactive
            dsst[ij] -= melt / f
        end
    end
end

# applied after the time stepping for adjustments that don't fit into a tendency
function Base.filter!(vars::Variables, sea_ice_model::ThermodynamicSeaIce, model::PrimitiveEquation)
    ℵ = vars.prognostic.ocean.sea_ice_concentration
    NF = eltype(ℵ)

    # freezing is an adjustment after the time step (not a tendency) so that it is independent
    # of the ocean time stepper
    if haskey(vars.prognostic.ocean, :sea_surface_temperature)
        sst = vars.prognostic.ocean.sea_surface_temperature
        (; freeze_rate, freezing_temperature) = sea_ice_model
        ocean = model.land_sea_mask.land_fraction.data .< 1     # at least partially ocean

        if haskey(vars.tendencies.ocean, :sea_surface_temperature)
            # interactive ocean: conserve SST - ℵ/freeze_rate (the ocean heat minus the latent heat of the ice)
            # 1. melt beyond the ice present (ℵ < 0) gives its latent heat back to the ocean
            sst.data .+= ocean .* max.(-ℵ.data, zero(NF)) ./ freeze_rate
            ℵ.data .= max.(ℵ.data, zero(NF))

            # 2. freeze the heat deficit below freezing into open water only, at most up to full cover;
            # the rest of the deficit stays in the ocean, it would thicken the ice
            Δℵ = ocean .* min.(freeze_rate .* max.(freezing_temperature .- sst.data, zero(NF)), one(NF) .- ℵ.data)
            ℵ.data .+= Δℵ
            sst.data .+= Δℵ ./ freeze_rate
        else
            # prescribed ocean: the sea surface temperature below freezing sets a minimum concentration
            # (independent of the time step as it does not accumulate), the SST is not changed
            ℵ.data .= max.(ℵ.data, ocean .* min.(freeze_rate .* max.(freezing_temperature .- sst.data, zero(NF)), one(NF)))
        end
    end

    # clamp sea ice concentration in [0, 1], bounds of the same type as Reactant warns for mixed types
    ℵ .= max.(min.(ℵ, one(NF)), zero(NF))
    return nothing
end
