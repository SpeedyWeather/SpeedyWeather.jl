abstract type AbstractBoundaryLayerDrag <: AbstractParameterization end

# every boundary layer is expected to write these on every time step
variables(::AbstractBoundaryLayerDrag) = (
    ParameterizationVariable(:boundary_layer_drag_momentum, GridXY(), desc = "Boundary layer coefficient for momentum", units = "1"),
    ParameterizationVariable(:boundary_layer_drag_heat, GridXY(), desc = "Boundary layer drag coefficient for heat", units = "1"),
    ParameterizationVariable(:boundary_layer_drag_humidity, GridXY(), desc = "Boundary layer drag coefficient for humidity", units = "1"),
    ParameterizationVariable(:boundary_layer_drag_momentum, GridXY(), desc = "Boundary layer land drag coefficient for momentum", units = "1", namespace = :land),
    ParameterizationVariable(:boundary_layer_drag_heat, GridXY(), desc = "Boundary layer land drag coefficient for heat", units = "1", namespace = :land),
    ParameterizationVariable(:boundary_layer_drag_humidity, GridXY(), desc = "Boundary layer land drag coefficient for humidity", units = "1", namespace = :land),
    ParameterizationVariable(:boundary_layer_drag_momentum, GridXY(), desc = "Boundary layer ocean drag coefficient for momentum", units = "1", namespace = :ocean),
    ParameterizationVariable(:boundary_layer_drag_heat, GridXY(), desc = "Boundary layer ocean drag coefficient for heat", units = "1", namespace = :ocean),
    ParameterizationVariable(:boundary_layer_drag_humidity, GridXY(), desc = "Boundary layer ocean drag coefficient for humidity", units = "1", namespace = :ocean),
)

export ConstantDrag
"""Constant boundary layer drag coefficient. Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct ConstantDrag{NF} <: AbstractBoundaryLayerDrag
    "[OPTION] Constant land drag coefficient [1]"
    @param land_drag::NF = 1.0e-3 (bounds = Nonnegative,)

    "[OPTION] Constant ocean drag coefficient [1]"
    @param ocean_drag::NF = 1.0e-3 (bounds = Nonnegative,)
end

Adapt.@adapt_structure ConstantDrag
ConstantDrag(SG::SpectralGrid; kwargs...) = ConstantDrag{SG.NF}(; kwargs...)
initialize!(::ConstantDrag, ::PrimitiveEquation) = nothing
@propagate_inbounds parameterization!(ij, vars, drag::ConstantDrag, boundary_layer, model) =
    boundary_layer_drag!(ij, vars, drag, model)

@propagate_inbounds function boundary_layer_drag!(ij, vars, scheme::ConstantDrag, model)
    land_fraction = model.land_sea_mask.land_fraction[ij]

    vars.parameterizations.boundary_layer_drag_momentum[ij] = land_fraction * scheme.land_drag + (1 - land_fraction) * scheme.ocean_drag
    vars.parameterizations.boundary_layer_drag_heat[ij] = land_fraction * scheme.land_drag + (1 - land_fraction) * scheme.ocean_drag
    vars.parameterizations.boundary_layer_drag_humidity[ij] = land_fraction * scheme.land_drag + (1 - land_fraction) * scheme.ocean_drag

    vars.parameterizations.land.boundary_layer_drag_momentum[ij] = scheme.land_drag
    vars.parameterizations.land.boundary_layer_drag_heat[ij] = scheme.land_drag
    vars.parameterizations.land.boundary_layer_drag_humidity[ij] = scheme.land_drag

    vars.parameterizations.ocean.boundary_layer_drag_momentum[ij] = scheme.ocean_drag
    vars.parameterizations.ocean.boundary_layer_drag_heat[ij] = scheme.ocean_drag
    vars.parameterizations.ocean.boundary_layer_drag_humidity[ij] = scheme.ocean_drag

    # drag over sea ice, for sea ice models with an ice surface temperature
    no_value = zero(scheme.ocean_drag)
    sea_ice_drag!(ij, vars, get_sea_ice(model), no_value, no_value, no_value, scheme, model)
    return nothing
end

"""$(TYPEDSIGNATURES)
Drag over the sea ice part of grid point `ij` for sea ice models with an ice surface temperature of their own (see
`ThermodynamicSeaIce`), returning the bulk Richardson number of the ocean part. Without (`PrescribedSeaIce`,
`nothing`) the ocean part is treated as open water and `Ri_water` is returned."""
@propagate_inbounds sea_ice_drag!(ij, vars, sea_ice, Ri_water, z, ΔΦ₀, drag, model) = Ri_water

export BulkRichardsonDrag

"""Boundary layer drag coefficient from the bulk Richardson number,
following Frierson, 2006, Journal of the Atmospheric Sciences.
$(TYPEDFIELDS)"""
@parameterized @kwdef struct BulkRichardsonDrag{NF} <: AbstractBoundaryLayerDrag
    "[OPTION] von Kármán constant [1]"
    @param von_Karman::NF = 0.4 (bounds = 0 .. 1,)

    "[OPTION] Bulk Richardson number at and above which the drag is minimal (stable mixing cutoff) [1]"
    @param Richardson_cutoff::NF = 10 (bounds = Positive,)

    "[OPTION] Drag minimum to avoid zero surface fluxes in stable conditions [1]"
    @param drag_min::NF = 1.0e-5 (bounds = Nonnegative,)
end

Adapt.@adapt_structure BulkRichardsonDrag
BulkRichardsonDrag(SG::SpectralGrid; kwargs...) = BulkRichardsonDrag{SG.NF}(; kwargs...)
initialize!(::BulkRichardsonDrag, ::PrimitiveEquation) = nothing

# additionally the bulk Richardson number that the drag is computed from, for parameterizations called
# afterwards that need it too (`BulkRichardsonDiffusion`) and would otherwise compute it again
variables(drag::BulkRichardsonDrag) = (
    invoke(variables, Tuple{AbstractBoundaryLayerDrag}, drag)...,
    ParameterizationVariable(:surface_bulk_richardson, GridXY(), desc = "Bulk Richardson number between the surface and the lowermost layer", units = "1"),
)

# function barrier
@propagate_inbounds parameterization!(ij, vars, drag::BulkRichardsonDrag, boundary_layer, model) =
    boundary_layer_drag!(ij, vars, drag, model)

@propagate_inbounds function boundary_layer_drag!(
        ij,
        vars,
        drag::BulkRichardsonDrag,
        model
    )
    (; atmosphere, planet, orography, time_stepping, land_sea_mask) = model
    # Height z [m] of lowermost layer above ground
    surface = size(vars.dynamics.geopotential, 2)    # surface index = nlayers
    (; gravity) = planet
    land_fraction = land_sea_mask.land_fraction[ij]
    z = vars.dynamics.geopotential[ij, surface] / gravity - orography.orography[ij]

    # maximum drag Cmax from that height, stable conditions would decrease Cmax towards 0
    # Frierson 2006, eq (12)
    κ = drag.von_Karman

    # Get surface roughness length (computed by the surface_roughness parameterization)
    z₀M_land = vars.parameterizations.land.momentum_roughness[ij]
    z₀H_land = vars.parameterizations.land.heat_roughness[ij]
    z₀Q_land = vars.parameterizations.land.humidity_roughness[ij]

    z₀M_ocean = vars.parameterizations.ocean.momentum_roughness[ij]
    z₀H_ocean = vars.parameterizations.ocean.heat_roughness[ij]
    z₀Q_ocean = vars.parameterizations.ocean.humidity_roughness[ij]

    C_M_land = neutral_transfer_coefficient(z, z₀M_land, z₀M_land, κ)
    C_H_land = neutral_transfer_coefficient(z, z₀M_land, z₀H_land, κ)
    C_Q_land = neutral_transfer_coefficient(z, z₀M_land, z₀Q_land, κ)

    C_M_ocean = neutral_transfer_coefficient(z, z₀M_ocean, z₀M_ocean, κ)
    C_H_ocean = neutral_transfer_coefficient(z, z₀M_ocean, z₀H_ocean, κ)
    C_Q_ocean = neutral_transfer_coefficient(z, z₀M_ocean, z₀Q_ocean, κ)

    # bulk Richardson number at lowermost layer from Frierson, 2006, eq. (15)
    # they call it Ri_a = Ri_land/Ri_ocean here
    ΔΦ₀ = gravity * z     # geopotential height relative to surface
    Ri_land, Ri_ocean = bulk_richardson_surface(ij, ΔΦ₀, vars, atmosphere, drag, time_stepping)
    # with sea ice: the drag over ice is stored separately, the ocean part's Ri is the mean of water and ice
    Ri_ocean_mean = sea_ice_drag!(ij, vars, get_sea_ice(model), Ri_ocean, z, ΔΦ₀, drag, model)
    vars.parameterizations.surface_bulk_richardson[ij] = land_fraction * Ri_land + (1 - land_fraction) * Ri_ocean_mean
    Ri_cutoff = drag.Richardson_cutoff
    (; drag_min) = drag

    # clamp to get the cases, eq (12-14), with a cutoff instead of Frierson's critical Richardson number
    # if Ri > Ri_cutoff then C = 0
    # if Ri_cutoff > Ri > 0 then = κ^2/log(z/z₀)^2 * (1-Ri/Ri_cutoff)^2
    # if Ri < 0 then κ^2/log(z/z₀)^2
    stability_land = (1 - clamp(Ri_land, 0, Ri_cutoff) / Ri_cutoff)^2
    stability_ocean = (1 - clamp(Ri_ocean, 0, Ri_cutoff) / Ri_cutoff)^2

    # unpack for readability
    (; land, ocean) = vars.parameterizations

    land.boundary_layer_drag_momentum[ij] = max(drag_min, C_M_land * stability_land)
    land.boundary_layer_drag_heat[ij] = max(drag_min, C_H_land * stability_land)
    land.boundary_layer_drag_humidity[ij] = max(drag_min, C_Q_land * stability_land)

    ocean.boundary_layer_drag_momentum[ij] = max(drag_min, C_M_ocean * stability_ocean)
    ocean.boundary_layer_drag_heat[ij] = max(drag_min, C_H_ocean * stability_ocean)
    ocean.boundary_layer_drag_humidity[ij] = max(drag_min, C_Q_ocean * stability_ocean)

    # For output reading
    vars.parameterizations.boundary_layer_drag_momentum[ij] =
        land_fraction * land.boundary_layer_drag_momentum[ij] + (1 - land_fraction) * ocean.boundary_layer_drag_momentum[ij]
    vars.parameterizations.boundary_layer_drag_heat[ij] =
        land_fraction * land.boundary_layer_drag_heat[ij] + (1 - land_fraction) * ocean.boundary_layer_drag_heat[ij]
    vars.parameterizations.boundary_layer_drag_humidity[ij] =
        land_fraction * land.boundary_layer_drag_humidity[ij] + (1 - land_fraction) * ocean.boundary_layer_drag_humidity[ij]

    return nothing
end

"""
$(TYPEDSIGNATURES)
Bulk transfer coefficient in the neutral limit, κ²/(log(z/z₀M) log(z/z₀X)), for the height `z` [m] of
the lowermost layer, the momentum roughness length `z₀M` [m] and the roughness length `z₀X` [m] of
momentum, heat or humidity. Should be z > z₀ (z = z₀ means infinitely high drag), so capped one order
of magnitude above the roughness length. A roughness length of exactly zero marks a surface type that
is absent at a grid point (the coefficient is then weighted by a zero land or ocean fraction). 1e-5 m
is used instead, as `log(z/0) = Inf` gives a zero coefficient but a NaN derivative (0 · ∞) in reverse
mode, e.g. with Reactant. Its value is irrelevant as long as it's positive, but it is only a replacement
for zero, not a lower bound: real roughness lengths below 1e-5 m are kept."""
@inline function neutral_transfer_coefficient(z, z₀M, z₀X, κ)
    z₀M = ifelse(z₀M > 0, z₀M, oftype(z₀M, 1.0e-5))
    z₀X = ifelse(z₀X > 0, z₀X, oftype(z₀X, 1.0e-5))
    zM = max(z, 10z₀M)
    zX = max(z, 10z₀X)
    return κ^2 / (log(zM / z₀M) * log(zX / z₀X))
end

"""
$(TYPEDSIGNATURES)
Bulk Richardson number between the lowermost layer and the land and ocean surface following
Frierson, 2006, eq. (15), Ri = ΔΦ₀ (Θ₁ - Θ₀) / (Θ₀ Vₛ²), with the virtual dry static energy
Θ₁ = cₚTᵥ + ΔΦ₀ of the lowermost layer and Θ₀ = cₚTᵥ₀ of the surface. Over land Tᵥ₀ uses the
uppermost soil layer temperature and humidity α q⋆ (as in `SurfaceLandHumidityFlux`), over ocean
the sea surface temperature and q⋆ (as in `SurfaceOceanHumidityFlux`). Returns `(Ri_land, Ri_ocean)`."""
@propagate_inbounds function bulk_richardson_surface(ij, ΔΦ₀, vars, atmosphere, drag, time_stepping)
    cₚ = atmosphere.heat_capacity
    temp = get_prognostic_step(vars.grid.temperature, time_stepping, drag)
    NF = eltype(temp)
    surface = size(temp, 2)     # surface index = nlayers
    ts_land = time_stepper(time_stepping, :land)
    ts_ocean = time_stepper(time_stepping, :ocean)

    # bulk Richardson number at lowermost layer N from Frierson, 2006, eq. (15)
    Vₛ = vars.parameterizations.surface_wind_speed[ij]
    pₛ = vars.parameterizations.surface_pressure[ij]
    Tₙ = temp[ij, surface]
    has_humidity = haskey(vars.grid, :humidity)
    q = has_humidity ? get_prognostic_step(vars.grid.humidity, time_stepping, drag)[ij, surface] : zero(NF)
    Θ₁ = cₚ * virtual_temperature(Tₙ, q, atmosphere) + ΔΦ₀  # virtual dry static energy at first model level (z=z)

    # Land surface, use top soil layer
    T_land = get_prognostic_step(vars.prognostic.land.soil_temperature, ts_land, drag)[ij, begin]
    α = haskey(vars.parameterizations.land, :soil_moisture_availability) ?
        vars.parameterizations.land.soil_moisture_availability[ij] : zero(NF)
    q_land = has_humidity ? α * saturation_humidity(T_land, pₛ, atmosphere) : zero(NF)  # scale by alpha like in surface fluxes
    Θ₀_land = cₚ * virtual_temperature(T_land, q_land, atmosphere)  # virtual dry static energy at land surface (z=0)

    # Ocean surface, use sea surface temperature
    SST = get_prognostic_step(vars.prognostic.ocean.sea_surface_temperature, ts_ocean, drag)[ij]
    q_ocean = has_humidity ? saturation_humidity(SST, pₛ, atmosphere) : zero(NF)
    Θ₀_ocean = cₚ * virtual_temperature(SST, q_ocean, atmosphere)  # virtual dry static energy at ocean surface (z=0)

    Ri_land = ΔΦ₀ * (Θ₁ - Θ₀_land) / (Θ₀_land * Vₛ^2)
    Ri_ocean = ΔΦ₀ * (Θ₁ - Θ₀_ocean) / (Θ₀_ocean * Vₛ^2)
    return Ri_land, Ri_ocean
end
