abstract type AbstractSurfaceHeatFlux <: AbstractParameterization end

export SurfaceHeatFlux

"""Composite surface (sensible) heat flux type that holds flux
for ocean and land (each of any type) separately. Fields are
$(TYPEDFIELDS)"""
@parameterized @kwdef struct SurfaceHeatFlux{Ocean, Land} <: AbstractSurfaceHeatFlux
    @component ocean::Ocean = SurfaceOceanHeatFlux()
    @component land::Land = SurfaceLandHeatFlux()
end

Adapt.@adapt_structure SurfaceHeatFlux

# abbreviate show for SurfaceHeatFlux to avoid printing all fields of ocean and land albedo in the main show
Base.show(io::IO, SHF::SurfaceHeatFlux) = show(io, SHF, values = false)

# generator function
function SurfaceHeatFlux(
        SG::SpectralGrid;
        ocean = SurfaceOceanHeatFlux(SG),
        land = SurfaceLandHeatFlux(SG)
    )
    return SurfaceHeatFlux(; ocean, land)
end

# determine variables by combining ocean and land variables
variables(SHF::SurfaceHeatFlux) = (
    ParameterizationVariable(:sensible_heat_flux, Grid2D(), desc = "Total surface sensible heat flux", units = "W/m^2"),
    variables(SHF.ocean)...,
    variables(SHF.land)...,
)

function initialize!(S::SurfaceHeatFlux, model::PrimitiveEquation)
    initialize!(S.ocean, model)
    initialize!(S.land, model)
    return nothing
end

# call first ocean flux then land flux
@propagate_inbounds function parameterization!(ij, vars, heat_flux::SurfaceHeatFlux, model)
    surface_heat_flux!(ij, vars, heat_flux.ocean, model)
    surface_heat_flux!(ij, vars, heat_flux.land, model)
    return nothing
end

export SurfaceOceanHeatFlux

"""Surface sensible heat flux parameterization over ocean. Calculates the 
turbulent exchange of sensible heat between the ocean surface and the atmosphere
based on temperature differences and wind speed. Uses bulk aerodynamic formulas
with drag coefficients. Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct SurfaceOceanHeatFlux{NF, FI <: AbstractRelaxationIntegration} <: AbstractSurfaceHeatFlux
    "[OPTION] Use drag coefficient from calculated following model.boundary_layer.drag"
    use_boundary_layer_drag::Bool = true

    "[OPTION] Or fixed drag coefficient for heat fluxes over ocean"
    @param drag::NF = 0.9e-3 (bounds = Nonnegative,)

    "[OPTION] Sea ice insulating surface heat fluxes [1], only for sea ice without a surface temperature (PrescribedSeaIce)"
    @param sea_ice_insulation::NF = 0.01 (bounds = Positive,)

    "[OPTION] Time integration of the flux into the lowermost layer"
    time_integration::FI = DEFAULT_FLUX_INTEGRATION()
end

Adapt.@adapt_structure SurfaceOceanHeatFlux
SurfaceOceanHeatFlux(SG::SpectralGrid; time_integration = DEFAULT_FLUX_INTEGRATION(), kwargs...) =
    SurfaceOceanHeatFlux{SG.NF, typeof(time_integration)}(; time_integration, kwargs...)
initialize!(::SurfaceOceanHeatFlux, ::PrimitiveEquation) = nothing

variables(::SurfaceOceanHeatFlux) = (
    ParameterizationVariable(:sensible_heat_flux, Grid2D(), desc = "Ocean sensible heat flux", units = "W/m^2", namespace = :ocean),
)

@propagate_inbounds function surface_heat_flux!(ij, vars, heat_flux::SurfaceOceanHeatFlux, model)

    nlayers = model.geometry.nlayers
    cₚ = model.atmosphere.heat_capacity
    ρ = vars.parameterizations.surface_air_density[ij]
    V₀ = vars.parameterizations.surface_wind_speed[ij]
    sea_ice_concentration = haskey(vars.prognostic.ocean, :sea_ice_concentration) ?
        vars.prognostic.ocean.sea_ice_concentration[ij] : zero(ρ)

    ts = time_stepper(model.time_stepping, :ocean)
    SST = get_prognostic_step(vars.prognostic.ocean.sea_surface_temperature, ts, heat_flux)
    T = vars.parameterizations.surface_air_temperature[ij]
    land_fraction = model.land_sea_mask.land_fraction[ij]
    pₛ = vars.parameterizations.surface_pressure[ij]            # surface pressure [Pa]

    # drag coefficient
    d = vars.parameterizations.ocean.boundary_layer_drag_heat[ij]
    drag_ocean = ifelse(heat_flux.use_boundary_layer_drag, d, heat_flux.drag)

    # SPEEDY documentation Eq. 54/56, land/sea fraction included
    # leave out *cₚ here but include below to avoid division
    conductance = ρ * drag_ocean * V₀    # mass conductance [kg/m²/s], = -∂flux/∂T without cₚ
    has_ice_surface = haskey(vars.prognostic.ocean, :sea_ice_surface_temperature)
    if has_ice_surface
        # sea ice with a surface temperature of its own (ThermodynamicSeaIce): open water and ice tiled,
        # each from its own surface temperature and drag (IFS CY50R1 Part IV Sec. 8.2.3)
        d_ice = vars.parameterizations.ocean.sea_ice_drag_heat[ij]
        conductance_ice = ρ * ifelse(heat_flux.use_boundary_layer_drag, d_ice, heat_flux.drag) * V₀
        T_ice = vars.prognostic.ocean.sea_ice_surface_temperature[ij]
        flux_ocean, conductance = tiled_flux(sea_ice_concentration, conductance, SST[ij], conductance_ice, T_ice, T)
        vars.parameterizations.ocean.sea_ice_heat_conductance[ij] = conductance_ice     # damped below
    else
        flux_ocean = conductance * (SST[ij] - T)

        # sea ice without a surface temperature (PrescribedSeaIce): insulation, more sea ice ⇒ smaller flux (ℵ / ℵ₀)
        insulation = 1 + sea_ice_concentration / heat_flux.sea_ice_insulation
        flux_ocean /= insulation
        conductance /= insulation
    end

    # damp explicit flux for stable time integration with thin lowermost layers, applied
    # before storing so that coupled ocean/land receive the flux the atmosphere receives
    damping = surface_flux_damping(heat_flux.time_integration, (1 - land_fraction) * conductance, pₛ, model)
    flux_ocean *= damping
    if has_ice_surface      # the ice surface balance uses the damped exchange, as the atmosphere receives it
        vars.parameterizations.ocean.sea_ice_heat_conductance[ij] *= damping
    end

    # store without weighting by land fraction for coupling [W/m²]
    vars.parameterizations.ocean.sensible_heat_flux[ij] = flux_ocean * cₚ   # to store ocean flux separately too
    flux_ocean *= (1 - land_fraction)                                       # weight by ocean fraction of land-sea mask

    # output/diagnostics: ocean sets the flux (=), land accumulates (+=)
    vars.parameterizations.sensible_heat_flux[ij] = flux_ocean * cₚ        # [W/m²]

    # accumulate with += into end=lowermost layer total flux
    dTdt = get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, heat_flux)
    dTdt[ij, nlayers] += surface_flux_to_tendency(flux_ocean, pₛ, model)
    return nothing
end

export SurfaceLandHeatFlux

"""Surface sensible heat flux parameterization over land. Calculates the 
turbulent exchange of sensible heat between the land surface and the atmosphere
based on soil temperature differences and wind speed. Uses bulk aerodynamic 
formulas with drag coefficients that can account for surface roughness. 
Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct SurfaceLandHeatFlux{NF, FI <: AbstractRelaxationIntegration} <: AbstractSurfaceHeatFlux
    "[OPTION] Use drag coefficient from calculated following model.boundary_layer.drag"
    use_boundary_layer_drag::Bool = true

    "[OPTION] Or fixed drag coefficient for heat fluxes over land"
    @param drag::NF = 1.2e-3 (bounds = Nonnegative,)       # for neutral stability

    "[OPTION] Snow insulation depth [m], e-folding depth reducing surface heat fluxes"
    @param snow_insulation_depth::NF = 0.05 (bounds = Positive,)

    "[OPTION] Time integration of the flux into the lowermost layer"
    time_integration::FI = DEFAULT_FLUX_INTEGRATION()
end

Adapt.@adapt_structure SurfaceLandHeatFlux
SurfaceLandHeatFlux(SG::SpectralGrid; time_integration = DEFAULT_FLUX_INTEGRATION(), kwargs...) =
    SurfaceLandHeatFlux{SG.NF, typeof(time_integration)}(; time_integration, kwargs...)
initialize!(::SurfaceLandHeatFlux, ::PrimitiveEquation) = nothing

variables(::SurfaceLandHeatFlux) = (
    ParameterizationVariable(:sensible_heat_flux, Grid2D(), desc = "Land sensible heat flux", units = "W/m^2", namespace = :land),
)

@propagate_inbounds function surface_heat_flux!(ij, vars, heat_flux::SurfaceLandHeatFlux, model)

    surface = model.geometry.nlayers
    cₚ = model.atmosphere.heat_capacity
    pₛ = vars.parameterizations.surface_pressure[ij]            # surface pressure [Pa]
    ρ = vars.parameterizations.surface_air_density[ij]
    V₀ = vars.parameterizations.surface_wind_speed[ij]

    # TODO actually implement skin temperature?
    soil_temperature = get_prognostic_step(vars.prognostic.land.soil_temperature, time_stepper(model.time_stepping, :land), heat_flux)
    T_skin_land = soil_temperature[ij, 1]                       # uppermost land layer with index 1
    T = vars.parameterizations.surface_air_temperature[ij]
    land_fraction = model.land_sea_mask.land_fraction[ij]
    snow_depth = haskey(vars.prognostic.land, :snow_depth) ?
        get_prognostic_step(vars.prognostic.land.snow_depth, time_stepper(model.time_stepping, :land), heat_flux)[ij] : zero(T)

    # drag coefficient
    d = vars.parameterizations.land.boundary_layer_drag_heat[ij]
    drag_land = ifelse(heat_flux.use_boundary_layer_drag, d, heat_flux.drag)

    # SPEEDY documentation Eq. 54/56, land/sea fraction included
    # leave out *cₚ here but include below to avoid division
    conductance = ρ * drag_land * V₀     # mass conductance [kg/m²/s], = -∂flux/∂T without cₚ
    flux_land = conductance * (T_skin_land - T)

    # snow insulation: deeper snow ⇒ smaller flux (S / S₀ depth scaling)
    insulation = 1 + snow_depth / heat_flux.snow_insulation_depth
    flux_land /= insulation

    # damp explicit flux for stable time integration with thin lowermost layers, applied
    # before storing so that coupled ocean/land receive the flux the atmosphere receives
    conductance /= insulation
    flux_land *= surface_flux_damping(heat_flux.time_integration, land_fraction * conductance, pₛ, model)

    # store without weighting by land fraction for coupling [W/m²]
    vars.parameterizations.land.sensible_heat_flux[ij] = flux_land * cₚ  # store land flux separately too
    flux_land *= land_fraction                  # weight by land fraction of land-sea mask

    # output/diagnose: ocean sets flux (=), land accumulates (+=)
    vars.parameterizations.sensible_heat_flux[ij] += flux_land * cₚ    # [W/m²]

    # accumulate with += into end=lowermost layer total flux
    dTdt = get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, heat_flux)
    dTdt[ij, surface] += surface_flux_to_tendency(flux_land, pₛ, model)
    return nothing
end

export PrescribedOceanHeatFlux

"""Prescribed surface sensible heat flux over ocean. Reads heat flux values
from external data sources instead of calculating them dynamically. Useful for
coupled model runs where ocean heat fluxes are provided by an ocean model
or for sensitivity experiments with fixed flux patterns."""
struct PrescribedOceanHeatFlux <: AbstractSurfaceHeatFlux end
Adapt.@adapt_structure PrescribedOceanHeatFlux
PrescribedOceanHeatFlux(::SpectralGrid) = PrescribedOceanHeatFlux()
initialize!(::PrescribedOceanHeatFlux, ::PrimitiveEquation) = nothing

variables(::PrescribedOceanHeatFlux) = (
    PrognosticVariable(:sensible_heat_flux, Grid2D(), desc = "Prescribed ocean sensible heat flux", units = "W/m^2", namespace = :ocean),
    ParameterizationVariable(:sensible_heat_flux, Grid2D(), desc = "Ocean sensible heat flux", units = "W/m^2", namespace = :ocean),
)

@propagate_inbounds function surface_heat_flux!(ij, vars, heat_flux::PrescribedOceanHeatFlux, model)
    land_fraction = model.land_sea_mask.land_fraction[ij]
    pₛ = vars.parameterizations.surface_pressure[ij]                    # surface pressure [Pa]
    cₚ = model.atmosphere.heat_capacity
    surface = model.geometry.nlayers

    # read in a prescribed flux
    flux_ocean = vars.prognostic.ocean.sensible_heat_flux[ij]

    # store without weighting by land fraction for coupling
    vars.parameterizations.ocean.sensible_heat_flux[ij] = flux_ocean    # store ocean flux separately too

    flux_ocean *= (1 - land_fraction)             # weight by ocean fraction of land-sea mask

    # output/diagnose: ocean sets flux (=), land accumulates (+=)
    vars.parameterizations.sensible_heat_flux[ij] = flux_ocean

    # accumulate with += into end=lowermost layer total flux
    flux_ocean /= cₚ                            # [W/m²] -> [K/s]
    dTdt = get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, heat_flux)
    dTdt[ij, surface] += surface_flux_to_tendency(flux_ocean, pₛ, model)
    return nothing
end

export PrescribedLandHeatFlux

"""Prescribed surface sensible heat flux over land. Reads heat flux values
from external data sources instead of calculating them dynamically. Useful for
coupled model runs where land heat fluxes are provided by a land model
or for sensitivity experiments with fixed flux patterns."""
struct PrescribedLandHeatFlux <: AbstractSurfaceHeatFlux end
Adapt.@adapt_structure PrescribedLandHeatFlux
PrescribedLandHeatFlux(::SpectralGrid) = PrescribedLandHeatFlux()
initialize!(::PrescribedLandHeatFlux, ::PrimitiveEquation) = nothing

variables(::PrescribedLandHeatFlux) = (
    PrognosticVariable(:sensible_heat_flux, Grid2D(), desc = "Prescribed land sensible heat flux", units = "W/m^2", namespace = :land),
    ParameterizationVariable(:sensible_heat_flux, Grid2D(), desc = "Land sensible heat flux", units = "W/m^2", namespace = :land),
)

@propagate_inbounds function surface_heat_flux!(ij, vars, heat_flux::PrescribedLandHeatFlux, model)
    land_fraction = model.land_sea_mask.land_fraction[ij]
    pₛ = vars.parameterizations.surface_pressure[ij]    # surface pressure [Pa]
    cₚ = model.atmosphere.heat_capacity
    surface = model.geometry.nlayers                    # indexing top to bottom

    # read in a prescribed flux
    flux_land = vars.prognostic.land.sensible_heat_flux[ij]

    # store without weighting by land fraction for coupling
    vars.parameterizations.land.sensible_heat_flux[ij] = flux_land  # store land flux separately too

    flux_land *= land_fraction                  # weight by land fraction of land-sea mask

    # output/diagnose: ocean sets flux (=), land accumulates (+=)
    vars.parameterizations.sensible_heat_flux[ij] += flux_land

    # accumulate with += into end=lowermost layer total flux
    flux_land /= cₚ                             # [W/m²] -> [K/s]
    dTdt = get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, heat_flux)
    dTdt[ij, surface] += surface_flux_to_tendency(flux_land, pₛ, model)
    return nothing
end
