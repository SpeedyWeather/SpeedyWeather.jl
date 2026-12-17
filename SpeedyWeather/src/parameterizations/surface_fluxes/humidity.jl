abstract type AbstractSurfaceHumidityFlux <: AbstractParameterization end

export SurfaceHumidityFlux

"""Composite surface humidity flux type that holds flux
for ocean and land (each of any type) separately. Fields are
$(TYPEDFIELDS)"""
@parameterized @kwdef struct SurfaceHumidityFlux{Ocean, Land} <: AbstractSurfaceHumidityFlux
    "[OPTION] Surface humidity flux parameterization for ocean surfaces"
    @component ocean::Ocean

    "[OPTION] Surface humidity flux parameterization for land surfaces"
    @component land::Land
end

Adapt.@adapt_structure SurfaceHumidityFlux

# abbreviate show for SurfaceHumidityFlux to avoid printing all fields of ocean and land albedo in the main show
Base.show(io::IO, SHF::SurfaceHumidityFlux) = show(io, SHF, values = false)

function SurfaceHumidityFlux(
        SG::SpectralGrid;
        ocean = SurfaceOceanHumidityFlux(SG),
        land = SurfaceLandHumidityFlux(SG)
    )
    return SurfaceHumidityFlux(; ocean, land)
end

# determine variables by combining ocean and land variables
variables(SHF::SurfaceHumidityFlux) = (
    ParameterizationVariable(:surface_humidity_flux, Grid2D(), desc = "Total surface humidity flux", units = "kg/m²/s"),
    variables(SHF.ocean)...,
    variables(SHF.land)...,
)

# initialize both
function initialize!(S::SurfaceHumidityFlux, model::PrimitiveWet)
    initialize!(S.ocean, model)
    initialize!(S.land, model)
    return nothing
end

# call first ocean flux then land flux
# order important as ocean sets the flux (=) and land accumulates (+=)
@propagate_inbounds function parameterization!(ij, vars, humidity_flux::SurfaceHumidityFlux, model)
    surface_humidity_flux!(ij, vars, humidity_flux.ocean, model)
    surface_humidity_flux!(ij, vars, humidity_flux.land, model)
    return nothing
end

export SurfaceOceanHumidityFlux
"""Humidity flux parameterization over ocean surfaces. Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct SurfaceOceanHumidityFlux{NF, FI <: AbstractRelaxationIntegration} <: AbstractSurfaceHumidityFlux
    "[OPTION] Use drag coefficient from calculated following model.boundary_layer.drag"
    use_boundary_layer_drag::Bool = true

    "[OPTION] Or fixed drag coefficient for humidity flux over ocean"
    @param drag::NF = 0.9e-3 (bounds = 0 .. 1,)

    "[OPTION] Sea ice insulating surface humidity fluxes [1], only for sea ice without a surface temperature (PrescribedSeaIce)"
    @param sea_ice_insulation::NF = 0.01 (bounds = 0 .. 1,)

    "[OPTION] Time integration of the flux into the lowermost layer"
    time_integration::FI = DEFAULT_FLUX_INTEGRATION()
end

Adapt.@adapt_structure SurfaceOceanHumidityFlux
SurfaceOceanHumidityFlux(SG::SpectralGrid; time_integration = DEFAULT_FLUX_INTEGRATION(), kwargs...) =
    SurfaceOceanHumidityFlux{SG.NF, typeof(time_integration)}(; time_integration, kwargs...)
initialize!(::SurfaceOceanHumidityFlux, ::PrimitiveWet) = nothing

variables(::SurfaceOceanHumidityFlux) = (
    ParameterizationVariable(:surface_humidity_flux, Grid2D(), desc = "Ocean surface humidity flux", units = "kg/m²/s", namespace = :ocean),
)

@propagate_inbounds function surface_humidity_flux!(
        ij, vars, humidity_flux::SurfaceOceanHumidityFlux, model
    )

    surface = model.geometry.nlayers
    ts = time_stepper(model.time_stepping, :ocean)
    SST = get_prognostic_step(vars.prognostic.ocean.sea_surface_temperature, ts, humidity_flux)

    # SATURATION HUMIDITY OVER OCEAN
    pₛ = vars.parameterizations.surface_pressure[ij]                    # surface pressure [Pa]
    sat_humid_ocean = saturation_humidity(SST[ij], pₛ, model.atmosphere)

    ρ = vars.parameterizations.surface_air_density[ij]
    V₀ = vars.parameterizations.surface_wind_speed[ij]
    land_fraction = model.land_sea_mask.land_fraction[ij]
    surface_humid = get_prognostic_step(vars.grid.humidity, model.time_stepping, humidity_flux)[ij, surface]
    sea_ice_concentration = haskey(vars.prognostic.ocean, :sea_ice_concentration) ?
        vars.prognostic.ocean.sea_ice_concentration[ij] : zero(SST[ij])

    # drag coefficient either from SurfaceHumidityFlux or from a central drag coefficient
    d = vars.parameterizations.ocean.boundary_layer_drag_humidity[ij]
    drag_ocean = ifelse(humidity_flux.use_boundary_layer_drag, d, humidity_flux.drag)

    # SPEEDY documentation eq. 55/57, but remove the max( ,0) to allow for surface condensation
    conductance = ρ * drag_ocean * V₀   # = -∂flux/∂q [kg/m²/s]
    has_ice_surface = haskey(vars.prognostic.ocean, :sea_ice_surface_temperature)
    if has_ice_surface
        # sea ice with a surface temperature of its own (ThermodynamicSeaIce): open water and ice tiled, each
        # saturated at its own surface temperature, with its own drag (IFS CY50R1 Part IV Sec. 8.2.3)
        d_ice = vars.parameterizations.ocean.sea_ice_drag_humidity[ij]
        conductance_ice = ρ * ifelse(humidity_flux.use_boundary_layer_drag, d_ice, humidity_flux.drag) * V₀
        T_ice = vars.prognostic.ocean.sea_ice_surface_temperature[ij]
        sat_humid_ice = saturation_humidity(T_ice, pₛ, model.atmosphere)
        flux_ocean, conductance = tiled_flux(
            sea_ice_concentration, conductance, sat_humid_ocean, conductance_ice, sat_humid_ice, surface_humid
        )
        vars.parameterizations.ocean.sea_ice_humidity_conductance[ij] = conductance_ice     # damped below
        vars.parameterizations.ocean.sea_ice_air_humidity[ij] = surface_humid
    else
        flux_ocean = conductance * (sat_humid_ocean - surface_humid)

        # sea ice without a surface temperature (PrescribedSeaIce): insulation, more sea ice ⇒ smaller flux (ℵ / ℵ₀)
        insulation = 1 + sea_ice_concentration / humidity_flux.sea_ice_insulation
        flux_ocean /= insulation
        conductance /= insulation
    end

    # damp explicit flux for stable time integration with thin lowermost layers, applied
    # before storing so that coupled ocean/land receive the flux the atmosphere receives
    damping = surface_flux_damping(humidity_flux.time_integration, (1 - land_fraction) * conductance, pₛ, model)
    flux_ocean *= damping
    if has_ice_surface      # the ice surface balance uses the damped exchange, as the atmosphere receives it
        vars.parameterizations.ocean.sea_ice_humidity_conductance[ij] *= damping
    end

    # store without weighting by land fraction for coupling
    vars.parameterizations.ocean.surface_humidity_flux[ij] = flux_ocean
    flux_ocean *= (1 - land_fraction)             # weight by ocean fraction of land-sea mask

    # output/diagnose: ocean sets flux (=), land accumulates (+=)
    vars.parameterizations.surface_humidity_flux[ij] = flux_ocean

    # accumulate with += into end=lowermost layer total flux
    dqdt = get_tendency_step(vars.tendencies.grid.humidity, model.time_stepping, humidity_flux)
    dqdt[ij, surface] += surface_flux_to_tendency(flux_ocean, pₛ, model)
    return nothing
end

export SurfaceLandHumidityFlux
"""Humidity flux parameterization over land surfaces. Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct SurfaceLandHumidityFlux{NF, FI <: AbstractRelaxationIntegration} <: AbstractSurfaceHumidityFlux
    "[OPTION] Use drag coefficient from calculated following model.boundary_layer.drag"
    use_boundary_layer_drag::Bool = true

    "[OPTION] Or fixed drag coefficient for humidity flux over land"
    @param drag::NF = 1.2e-3 (bounds = 0 .. 1,)

    "[OPTION] Snow insulation depth [m], e-folding depth controlling how snow insulates surface humidity fluxes"
    @param snow_insulation_depth::NF = 0.05 (bounds = 0 .. 1,)

    "[OPTION] Time integration of the flux into the lowermost layer"
    time_integration::FI = DEFAULT_FLUX_INTEGRATION()
end

Adapt.@adapt_structure SurfaceLandHumidityFlux
SurfaceLandHumidityFlux(SG::SpectralGrid; time_integration = DEFAULT_FLUX_INTEGRATION(), kwargs...) =
    SurfaceLandHumidityFlux{SG.NF, typeof(time_integration)}(; time_integration, kwargs...)
initialize!(::SurfaceLandHumidityFlux, ::PrimitiveWet) = nothing

variables(::SurfaceLandHumidityFlux) = (
    ParameterizationVariable(:surface_humidity_flux, Grid2D(), desc = "Land surface humidity flux", units = "kg/m²/s", namespace = :land),
)

@propagate_inbounds function surface_humidity_flux!(ij, vars, humidity_flux::SurfaceLandHumidityFlux, model)

    # TODO use a skin temperature?
    ts = time_stepper(model.time_stepping, :land)
    soil_temperature = get_prognostic_step(vars.prognostic.land.soil_temperature, ts, humidity_flux)
    T = soil_temperature[ij, 1]  # uppermost land layer with index 1
    snow_depth = get_prognostic_step(vars.prognostic.land.snow_depth, ts, humidity_flux)[ij]
    α = vars.parameterizations.land.soil_moisture_availability[ij]

    # SATURATION HUMIDITY OVER LAND
    pₛ = vars.parameterizations.surface_pressure[ij]                    # surface pressure [Pa]
    sat_humid_land = saturation_humidity(T, pₛ, model.atmosphere)

    ρ = vars.parameterizations.surface_air_density[ij]
    V₀ = vars.parameterizations.surface_wind_speed[ij]
    land_fraction = model.land_sea_mask.land_fraction[ij]
    surface = model.geometry.nlayers                    # indexing top to bottom
    surface_humid = get_prognostic_step(vars.grid.humidity, model.time_stepping, humidity_flux)[ij, surface]

    # drag coefficient either from SurfaceLandHumidityFlux or from a central drag coefficient
    d = vars.parameterizations.land.boundary_layer_drag_humidity[ij]
    drag_land = humidity_flux.use_boundary_layer_drag ? d : humidity_flux.drag

    # SPEEDY documentation eq. 55/57 but remove the max( ,0) to allow for surface condensation
    conductance = ρ * drag_land * V₀    # = -∂flux/∂q [kg/m²/s]
    flux_land = conductance * (α * sat_humid_land - surface_humid)

    # snow insulation: deeper snow ⇒ smaller flux (S / S₀ depth scaling)
    insulation = 1 + snow_depth / humidity_flux.snow_insulation_depth
    flux_land /= insulation

    # damp explicit flux for stable time integration with thin lowermost layers, applied
    # before storing so that coupled ocean/land receive the flux the atmosphere receives
    conductance /= insulation
    flux_land *= surface_flux_damping(humidity_flux.time_integration, land_fraction * conductance, pₛ, model)

    # store without weighting by land fraction for coupling
    vars.parameterizations.land.surface_humidity_flux[ij] = flux_land    # [kg/m²/s]
    flux_land *= land_fraction             # weight by land fraction of land-sea mask

    # output/diagnose: ocean sets flux (=), land accumulates (+=)
    vars.parameterizations.surface_humidity_flux[ij] += flux_land

    # accumulate with += into end=lowermost layer total flux
    dqdt = get_tendency_step(vars.tendencies.grid.humidity, model.time_stepping, humidity_flux)
    dqdt[ij, surface] += surface_flux_to_tendency(flux_land, pₛ, model)
    return nothing
end

export PrescribedOceanHumidityFlux
"""Prescribed humidity flux over ocean surfaces. Applies surface humidity flux from
`progn.ocean.surface_humidity_flux`. $(TYPEDFIELDS)"""
struct PrescribedOceanHumidityFlux <: AbstractSurfaceHumidityFlux end
Adapt.@adapt_structure PrescribedOceanHumidityFlux
PrescribedOceanHumidityFlux(::SpectralGrid) = PrescribedOceanHumidityFlux()
initialize!(::PrescribedOceanHumidityFlux, ::PrimitiveWet) = nothing

variables(::PrescribedOceanHumidityFlux) = (
    PrognosticVariable(:surface_humidity_flux, Grid2D(), desc = "Prescribed ocean surface humidity flux", units = "kg/m²/s", namespace = :ocean),
    ParameterizationVariable(:surface_humidity_flux, Grid2D(), desc = "Ocean surface humidity flux", units = "kg/m²/s", namespace = :ocean),
)

@propagate_inbounds function surface_humidity_flux!(ij, vars, humidity_flux::PrescribedOceanHumidityFlux, model)
    land_fraction = model.land_sea_mask.land_fraction[ij]
    pₛ = vars.parameterizations.surface_pressure[ij]    # surface pressure [Pa]
    surface = model.geometry.nlayers

    # read in a prescribed flux
    flux_ocean = vars.prognostic.ocean.surface_humidity_flux[ij]

    # store without weighting by land fraction for coupling
    vars.parameterizations.ocean.surface_humidity_flux[ij] = flux_ocean
    flux_ocean *= (1 - land_fraction)                   # weight by ocean fraction of land-sea mask

    # output/diagnose: ocean sets flux (=), land accumulates (+=)
    vars.parameterizations.surface_humidity_flux[ij] = flux_ocean

    # accumulate with += into end=lowermost layer total flux
    dqdt = get_tendency_step(vars.tendencies.grid.humidity, model.time_stepping, humidity_flux)
    dqdt[ij, surface] += surface_flux_to_tendency(flux_ocean, pₛ, model)
    return nothing
end

export PrescribedLandHumidityFlux
"""Prescribed humidity flux over land surfaces. Applies surface humidity flux from
`progn.land.surface_humidity_flux`. $(TYPEDFIELDS)"""
struct PrescribedLandHumidityFlux <: AbstractSurfaceHumidityFlux end
Adapt.@adapt_structure PrescribedLandHumidityFlux
PrescribedLandHumidityFlux(::SpectralGrid) = PrescribedLandHumidityFlux()
initialize!(::PrescribedLandHumidityFlux, ::PrimitiveWet) = nothing

variables(::PrescribedLandHumidityFlux) = (
    PrognosticVariable(:surface_humidity_flux, Grid2D(), desc = "Prescribed land surface humidity flux", units = "kg/m²/s", namespace = :land),
    ParameterizationVariable(:surface_humidity_flux, Grid2D(), desc = "Land surface humidity flux", units = "kg/m²/s", namespace = :land),
)

@propagate_inbounds function surface_humidity_flux!(ij, vars, humidity_flux::PrescribedLandHumidityFlux, model)
    land_fraction = model.land_sea_mask.land_fraction[ij]
    pₛ = vars.parameterizations.surface_pressure[ij]       # surface pressure [Pa]
    surface = model.geometry.nlayers

    # read in a prescribed flux
    flux_land = vars.prognostic.land.surface_humidity_flux[ij]

    # store without weighting by land fraction for coupling
    vars.parameterizations.land.surface_humidity_flux[ij] = flux_land
    flux_land *= land_fraction                  # weight by ocean fraction of land-sea mask

    # output/diagnose: ocean sets flux (=), land accumulates (+=)
    vars.parameterizations.surface_humidity_flux[ij] += flux_land

    # accumulate with += into end=lowermost layer total flux
    dqdt = get_tendency_step(vars.tendencies.grid.humidity, model.time_stepping, humidity_flux)
    dqdt[ij, surface] += surface_flux_to_tendency(flux_land, pₛ, model)
    return nothing
end
