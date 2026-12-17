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
Check that the surface air temperature, which the radiation uses for the sea ice emission (see `ocean_surface_emission`),
is computed before it is used: `:boundary_layer` has to come before `:radiation` in `model.parameterizations`,
otherwise the radiation would read the surface air temperature of the previous time step (or zeros in the first).
Called when the sea ice model is initialized. Models without one of the two parameterizations pass."""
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

"""Thermodynamic sea ice model with the sea ice volume per unit ocean area `V` [m] as prognostic variable.
The sea ice concentration ℵ and the ice thickness `h` follow from `V`: the thickness is tied to the concentration,
`h(ℵ) = h_thin + (h_pack - h_thin)ℵ`, so that low concentrations represent thin, new ice and full cover thick pack
ice, with `V = ℵ h(ℵ)`, see `sea_ice_concentration` (a closure chosen for SpeedyWeather, not from the literature).
Beyond full cover (`V > h_pack`) the ice thickens. Heat is conducted through the ice (zero-layer model of Semtner,
1976), `F_c = k (T_f - T_i) / h`. The ice surface temperature `T_i` is a prognostic variable solved in the sea ice
time step from the ice surface energy balance with radiation, conduction and the sensible and latent heat exchange
with the air (see `sea_ice_surface_balance`). Radiation, surface fluxes and drag of the next time step use it.
Freezing, bottom melt and top melt all change `V` by the energy they use, so that the ocean heat content minus the
latent heat stored in sea ice is conserved. Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct ThermodynamicSeaIce{NF} <: AbstractDynamicSeaIce
    "[OPTION] Freezing temperature of sea water [K]"
    @param freezing_temperature::NF = 273.15 - 1.8 (bounds = Positive,)

    "[OPTION] Melting temperature of the sea ice surface, upper bound of the ice surface temperature [K]"
    @param melting_temperature::NF = 273.15 (bounds = Positive,)

    "[OPTION] Lower bound of the ice surface temperature [K], guards the balance against unphysical inputs"
    @param minimum_temperature::NF = 150 (bounds = Positive,)

    "[OPTION] Thermal conductivity of sea ice [W/m/K]"
    @param conductivity::NF = 2 (bounds = Positive,)

    "[OPTION] Ice thickness at vanishing concentration, i.e. of new, thin ice [m]"
    @param thin_ice_thickness::NF = 0.2 (bounds = Positive,)

    "[OPTION] Ice thickness at full cover, i.e. of pack ice [m], at least `thin_ice_thickness`"
    @param pack_ice_thickness::NF = 2.5 (bounds = Positive,)

    "[OPTION] Density of sea ice [kg/m³]"
    @param density::NF = 917 (bounds = Positive,)

    "[OPTION] Latent heat of fusion of sea ice [J/kg]"
    @param latent_heat_fusion::NF = 3.34e5 (bounds = Positive,)

    "[OPTION] Heat transfer coefficient of the ocean boundary layer under the ice for bottom melt [1], McPhee (1992), Icepack"
    @param basal_heat_transfer_coefficient::NF = 0.006 (bounds = Nonnegative,)

    "[OPTION] Friction velocity of the ocean under the ice for bottom melt [m/s], Icepack's minimum (no ocean currents)"
    @param ocean_friction_velocity::NF = 0.005 (bounds = Nonnegative,)

    "[OPTION] Roughness length of the ice surface for heat and humidity [m], IFS CY50R1 Part IV Sec. 3.2.4"
    @param roughness_length::NF = 1.0e-3 (bounds = Positive,)

    "[OPTION] Number of Newton steps solving for the ice surface temperature"
    newton_steps::Int = 6

    "[OPTION] Heat capacity per area [J/m²/K] with which ice freezes over a prescribed (not interactive) ocean, 50 m of water"
    @param prescribed_ocean_heat_capacity::NF = 4184 * 1000 * 50 (bounds = Positive,)
end

# immutable and adapted: a core component of the model, so the radiation can dispatch on it inside (GPU) kernels
Adapt.@adapt_structure ThermodynamicSeaIce
ThermodynamicSeaIce(SG::SpectralGrid; kwargs...) = ThermodynamicSeaIce{SG.NF}(; kwargs...)
initialize!(::ThermodynamicSeaIce, model::AbstractModel) = nothing   # emits at its own surface temperature

function variables(::ThermodynamicSeaIce, model::AbstractModel)
    nsteps = get_nsteps(model.time_stepping, :ocean)
    pg = nsteps.prognostic
    tg = nsteps.tendency
    return (
        # the ice volume is the prognostic variable, time stepped with the top melt as tendency
        PrognosticVariable(:sea_ice_volume, OceanXYT(pg), namespace = :ocean, desc = "Sea ice volume per unit ocean area", units = "m"),
        TendencyVariable(:sea_ice_volume, OceanXYT(tg), namespace = :ocean, desc = "Tendency of sea ice volume", units = "m/s"),
        # the concentration follows from the volume (no tendency, so not time stepped), read by albedo, fluxes, radiation
        PrognosticVariable(:sea_ice_concentration, OceanXYT(pg), namespace = :ocean, desc = "Sea ice concentration", units = "1"),
        # solved in the sea ice time step, read by the next step's radiation, drag and surface fluxes (no tendency)
        PrognosticVariable(:sea_ice_surface_temperature, GridXY(), namespace = :ocean, desc = "Sea ice surface temperature", units = "K"),
        # exchange with the air over the ice part, written by the drag and the surface fluxes for the ice surface balance
        ParameterizationVariable(:sea_ice_drag_heat, Grid2D(), namespace = :ocean, desc = "Boundary layer drag coefficient for heat over sea ice", units = "1"),
        ParameterizationVariable(:sea_ice_drag_humidity, Grid2D(), namespace = :ocean, desc = "Boundary layer drag coefficient for humidity over sea ice", units = "1"),
        ParameterizationVariable(:sea_ice_heat_conductance, Grid2D(), namespace = :ocean, desc = "Sensible heat exchange over sea ice, ρ C_H V damped", units = "kg/m^2/s"),
        ParameterizationVariable(:sea_ice_humidity_conductance, Grid2D(), namespace = :ocean, desc = "Humidity exchange over sea ice, ρ C_Q V damped", units = "kg/m^2/s"),
        ParameterizationVariable(:sea_ice_air_humidity, Grid2D(), namespace = :ocean, desc = "Air humidity the humidity flux over sea ice uses", units = "kg/kg"),
        ParameterizationVariable(:sea_ice_conductive_flux, Grid2D(), namespace = :ocean, desc = "Heat conducted from the ocean through the sea ice, per ocean area", units = "W/m^2"),
        ParameterizationVariable(:sea_ice_top_melt, Grid2D(), namespace = :ocean, desc = "Heat flux melting sea ice at its surface, per ocean area", units = "W/m^2"),
    )
end

"""$(TYPEDSIGNATURES)
Sea ice thickness [m] at concentration `ℵ`, linear between `thin_ice_thickness` at ℵ = 0 and
`pack_ice_thickness` at ℵ = 1."""
@inline sea_ice_thickness(ℵ, sea_ice::ThermodynamicSeaIce) =
    sea_ice_thickness(ℵ, sea_ice.thin_ice_thickness, sea_ice.pack_ice_thickness)
@inline sea_ice_thickness(ℵ, h_thin, h_pack) = h_thin + (max(h_pack, h_thin) - h_thin) * ℵ   # pack at least thin

"""$(TYPEDSIGNATURES)
Sea ice thickness [m] of the ice volume per unit ocean area `V` [m]: `h(ℵ(V))` up to full cover, beyond which
(`V > pack_ice_thickness`) the ice thickens, i.e. `h = V` at full cover."""
@inline sea_ice_thickness_from_volume(V, sea_ice::ThermodynamicSeaIce) =
    sea_ice_thickness_from_volume(V, sea_ice.thin_ice_thickness, sea_ice.pack_ice_thickness)
@inline sea_ice_thickness_from_volume(V, h_thin, h_pack) =
    sea_ice_thickness(sea_ice_concentration(V, h_thin, h_pack), h_thin, h_pack) + max(V - max(h_pack, h_thin), zero(V))

"""$(TYPEDSIGNATURES)
Sea ice volume per unit ocean area [m] at concentration `ℵ ∈ [0, 1]`, `V = ℵ h(ℵ)`."""
@inline sea_ice_volume(ℵ, sea_ice::ThermodynamicSeaIce) = sea_ice_volume(ℵ, sea_ice.thin_ice_thickness, sea_ice.pack_ice_thickness)
@inline sea_ice_volume(ℵ, h_thin, h_pack) = ℵ * sea_ice_thickness(ℵ, h_thin, h_pack)

"""$(TYPEDSIGNATURES)
Sea ice concentration [1] of the ice volume per unit ocean area `V` [m], the exact inverse of `V = ℵ h(ℵ)`,
written such that it never divides by `pack_ice_thickness - thin_ice_thickness` (which may be zero) and its
denominator is at least `2thin_ice_thickness`. One for `V ≥ pack_ice_thickness`, zero for `V ≤ 0`. Branch-free."""
@inline sea_ice_concentration(V, sea_ice::ThermodynamicSeaIce) =
    sea_ice_concentration(V, sea_ice.thin_ice_thickness, sea_ice.pack_ice_thickness)
@inline function sea_ice_concentration(V, h_thin, h_pack)
    h_pack = max(h_pack, h_thin)    # pack ice at least as thick as thin ice, else the sqrt could be of a negative
    V = clamp(V, zero(V), h_pack)
    ℵ = 2V / (h_thin + sqrt(h_thin^2 + 4 * (h_pack - h_thin) * V))
    return min(ℵ, one(ℵ))
end

"""$(TYPEDSIGNATURES)
Ice surface temperature `T_i` [K] from the surface energy balance of zero-layer sea ice (Semtner, 1976), with the
sensible and latent heat exchange with the air from the ice surface temperature (as each surface tile in the IFS,
CY50R1 Part IV eq. 8.25)

    ϵσT_i⁴ + G (T_i - T_f) + cₚC_H (T_i - T_a) + Lᵥ C_Q (q_sat(T_i) - q_a) = absorbed_radiation

with `absorbed_radiation` [W/m²] the absorbed shortwave and the downward longwave radiation, `G = k/h` [W/m²/K] the
conductance of the ice, `T_f` the freezing temperature at the ice base, `sensible_conductance = cₚC_H` [W/m²/K] and
`latent_conductance = Lᵥ C_Q` [W/m²] the exchange with the air of temperature `T_a` and humidity `q_a`, where
`C_H = ρ C_h |V|` and `C_Q = ρ C_q |V|` [kg/m²/s] as in the surface fluxes. Solved with `nsteps` Newton steps
(branch-free) from `T_start`, each step bounded below by `T_min`, then capped at the melting temperature `T_m`.
The left-hand side is increasing in `T_i`. The lower bound only acts on unphysical inputs (e.g. a negative surface
shortwave radiation) that leave the balance without a solution at a physical temperature, where Newton would
otherwise go towards 0 K and below.
Returns `T_i`, the conductive flux `F_c = G (T_f - T_i)` [W/m²] (positive upward, cooling the ocean) and the surplus
`max(absorbed_radiation + F_c - ϵσT_i⁴ - sensible - latent, 0)` [W/m²] that melts ice at the top when `T_i` is capped.
Six steps from the previous time step's `T_i` meet Icepack's tolerances (5e-4 K, 1e-3 W/m² or one Float32 step of
`T_i`) in all tested cases (thin to thick ice, calm to windy, up to 40 K away from the solution, see the tests)."""
@inline function sea_ice_surface_balance(
        absorbed_radiation, conductance, ϵσ, sensible_conductance, latent_conductance,
        T_air, q_air, surface_pressure, atmosphere, T_freeze, T_min, T_melt, T_start, nsteps,
    )
    T = T_start
    for _ in 1:nsteps
        T² = T * T                          # powers from squares, as ^4 is expensive on GPUs
        q_sat = saturation_humidity(T, surface_pressure, atmosphere)
        f = ϵσ * T² * T² + conductance * (T - T_freeze) + sensible_conductance * (T - T_air) +
            latent_conductance * (q_sat - q_air) - absorbed_radiation
        dfdT = 4ϵσ * T² * T + conductance + sensible_conductance +
            latent_conductance * grad_saturation_humidity(T, surface_pressure, atmosphere)    # > 0
        T = max(T - f / dfdT, T_min)       # bounded below, see docstring
    end
    T = min(T, T_melt)                      # the ice surface cannot be warmer than melting
    F_c = conductance * (T_freeze - T)      # conducted from the ice base (ocean) to the ice surface
    # energy left at the surface to melt ice at T = T_melt, not negative (the Newton residual stays with the ocean)
    T² = T * T
    sensible = sensible_conductance * (T - T_air)
    latent = latent_conductance * (saturation_humidity(T, surface_pressure, atmosphere) - q_air)
    surplus = max(absorbed_radiation + F_c - ϵσ * T² * T² - sensible - latent, zero(T))
    return T, F_c, surplus
end

# initialize the ice volume from the concentration (zero unless set before) after the ocean initial conditions
function initialize!(vars::Variables, sea_ice::ThermodynamicSeaIce, model::PrimitiveEquation)
    V = vars.prognostic.ocean.sea_ice_volume.data
    ℵ = vars.prognostic.ocean.sea_ice_concentration.data
    NF = eltype(V)
    (; thin_ice_thickness, pack_ice_thickness) = sea_ice
    ocean = model.land_sea_mask.land_fraction.data .< 1     # at least partially ocean
    V .= ifelse.(ocean, sea_ice_volume.(clamp.(ℵ, zero(NF), one(NF)), thin_ice_thickness, pack_ice_thickness), zero(NF))
    ℵ .= sea_ice_concentration.(V, thin_ice_thickness, pack_ice_thickness)
    # ice starts at freezing (a restart file overwrites this afterwards)
    vars.prognostic.ocean.sea_ice_surface_temperature.data .= sea_ice.freezing_temperature
    return nothing
end

function timestep!(vars::Variables, sea_ice::ThermodynamicSeaIce, model::PrimitiveEquation)
    # the ice surface balance (ice surface temperature, conduction, top melt) after this step's radiation and fluxes
    sea_ice_surface_temperature!(vars, sea_ice, model)

    dV = get_tendency_step(vars.tendencies.ocean.sea_ice_volume, time_stepper(model.time_stepping, :ocean), sea_ice)
    top_melt = vars.parameterizations.ocean.sea_ice_top_melt
    (; land_fraction) = model.land_sea_mask

    @boundscheck size(dV) == size(top_melt) || throw(BoundsError())
    ρL⁻¹ = inv(sea_ice.density * sea_ice.latent_heat_fusion)       # [m³/J] ice volume per energy

    launch!(architecture(dV), LinearWorkOrder, size(dV), sea_ice_kernel!, dV, top_melt, land_fraction, ρL⁻¹)
    return nothing
end

"""$(TYPEDSIGNATURES)
Solve the ice surface energy balance (`sea_ice_surface_balance`) where there is sea ice, with this time step's
absorbed shortwave (ice albedo) and downward longwave radiation and the exchange with the air of the surface fluxes,
starting from the previous time step's ice surface temperature. Writes the ice surface temperature, which the
radiation, drag and fluxes of the next time step use, and the conductive flux and top melt (per ocean area), which the
slab ocean and the ice volume use in this time step. Without ice the ice surface temperature is reset to freezing,
the temperature new ice starts with. The ice emits with the ocean emissivity of the longwave radiation scheme
(`ocean_emissivity`). The slab ocean is charged the fluxes the atmosphere received from the ice surface temperature
of the previous time step, so energy is conserved also though the balance is solved afterwards."""
function sea_ice_surface_temperature!(vars::Variables, sea_ice::ThermodynamicSeaIce, model::PrimitiveEquation)
    ts = time_stepper(model.time_stepping, :ocean)
    ℵ = get_prognostic_step(vars.prognostic.ocean.sea_ice_concentration, ts, sea_ice)
    V = get_prognostic_step(vars.prognostic.ocean.sea_ice_volume, ts, sea_ice)
    T_ice = vars.prognostic.ocean.sea_ice_surface_temperature
    ocean = vars.parameterizations.ocean
    parameterizations = vars.parameterizations
    NF = eltype(T_ice)

    # the ice albedo of ocean albedos with sea ice (OceanSeaIceAlbedo, JinOceanAlbedo), else the ocean albedo the
    # shortwave radiation used over the ice; without radiation or surface fluxes these terms are zero
    albedo = haskey(ocean, :sea_ice_albedo) ? ocean.sea_ice_albedo : haskey(ocean, :albedo) ? ocean.albedo : nothing
    shortwave_down = haskey(parameterizations, :surface_shortwave_down) ? parameterizations.surface_shortwave_down : nothing
    longwave_down = haskey(parameterizations, :surface_longwave_down) ? parameterizations.surface_longwave_down : nothing
    air_temperature = haskey(parameterizations, :surface_air_temperature) ? parameterizations.surface_air_temperature : nothing

    params = (;
        ϵσ = convert(NF, ocean_emissivity(model) * model.atmosphere.stefan_boltzmann),
        cₚ = convert(NF, model.atmosphere.heat_capacity),
        Lᵥ = convert(NF, latent_heat_condensation(model.atmosphere)),
        conductivity = convert(NF, sea_ice.conductivity),
        h_thin = convert(NF, sea_ice.thin_ice_thickness),
        h_pack = convert(NF, sea_ice.pack_ice_thickness),
        T_f = convert(NF, sea_ice.freezing_temperature),
        T_min = convert(NF, sea_ice.minimum_temperature),
        T_m = convert(NF, sea_ice.melting_temperature),
        nsteps = sea_ice.newton_steps,
    )

    launch!(
        architecture(T_ice), LinearWorkOrder, size(T_ice), sea_ice_surface_kernel!,
        T_ice, ocean.sea_ice_conductive_flux, ocean.sea_ice_top_melt, ℵ, V, model.land_sea_mask.land_fraction,
        albedo, shortwave_down, longwave_down, air_temperature, ocean.sea_ice_air_humidity,
        ocean.sea_ice_heat_conductance, ocean.sea_ice_humidity_conductance, parameterizations.surface_pressure,
        model.atmosphere, params,
    )
    return nothing
end

@kernel inbounds = true function sea_ice_surface_kernel!(
        T_ice, conductive_flux, top_melt, ℵ, V, land_fraction, albedo, shortwave_down, longwave_down,
        air_temperature, air_humidity, heat_conductance, humidity_conductance, surface_pressure, atmosphere, params,
    )
    ij = @index(Global, Linear)     # every grid point ij
    (; ϵσ, cₚ, Lᵥ, conductivity, h_thin, h_pack, T_f, T_min, T_m, nsteps) = params
    concentration = ℵ[ij]

    if land_fraction[ij] < 1 && concentration > 0      # sea ice
        absorbed_radiation = (1 - value_or_zero(albedo, ij)) * value_or_zero(shortwave_down, ij) + value_or_zero(longwave_down, ij)
        conductance = conductivity / sea_ice_thickness_from_volume(V[ij], h_thin, h_pack)
        T, F_c, surplus = sea_ice_surface_balance(
            absorbed_radiation, conductance, ϵσ, cₚ * heat_conductance[ij], Lᵥ * humidity_conductance[ij],
            value_or_zero(air_temperature, ij), air_humidity[ij], surface_pressure[ij], atmosphere, T_f, T_min,
            T_m, T_ice[ij], nsteps,
        )
        T_ice[ij] = T
        conductive_flux[ij] = concentration * F_c       # [W/m²] per ocean area, cools the ocean
        top_melt[ij] = concentration * surplus          # [W/m²] per ocean area, melts ice at the top
    else
        T_ice[ij] = T_f                                 # new ice starts at freezing
        conductive_flux[ij] = 0
        top_melt[ij] = 0
    end
end

# value of an optional field at ij, zero (strong) without that field
@inline value_or_zero(field, ij) = field[ij]
@inline value_or_zero(::Nothing, ij) = false

@kernel inbounds = true function sea_ice_kernel!(dV, top_melt, land_fraction, ρL⁻¹)
    ij = @index(Global, Linear)     # every grid point ij
    if land_fraction[ij] < 1        # at least partially ocean
        dV[ij] = -top_melt[ij] * ρL⁻¹               # melt at the top [m/s]
    end
end

# applied after the time step: the ocean freezes ice or melts it from below as exact energy adjustments
function Base.filter!(vars::Variables, sea_ice::ThermodynamicSeaIce, model::PrimitiveEquation)
    V = vars.prognostic.ocean.sea_ice_volume.data
    ℵ = vars.prognostic.ocean.sea_ice_concentration.data
    NF = eltype(V)
    land_fraction = model.land_sea_mask.land_fraction.data

    # only an interactive ocean (with an SST tendency) pays and receives the latent heat
    has_sst = haskey(vars.prognostic.ocean, :sea_surface_temperature)
    interactive = has_sst && haskey(vars.tendencies.ocean, :sea_surface_temperature)
    sst = has_sst ? vars.prognostic.ocean.sea_surface_temperature.data : V    # V as a placeholder, not used without SST
    heat_capacity = interactive ? ocean_heat_capacity(model.ocean, sea_ice) : sea_ice.prescribed_ocean_heat_capacity

    params = (;
        has_sst,
        interactive,
        heat_capacity = convert(NF, heat_capacity),
        Δt = convert(NF, time_step(model.time_stepping, :ocean, vars.prognostic.clock)),
        ρL = convert(NF, sea_ice.density * sea_ice.latent_heat_fusion),     # [J/m³] latent heat stored per ice volume
        T_f = convert(NF, sea_ice.freezing_temperature),
        γ = convert(NF, basal_melt_coefficient(model.ocean, sea_ice)),
        h_thin = convert(NF, sea_ice.thin_ice_thickness),
        h_pack = convert(NF, sea_ice.pack_ice_thickness),
    )

    # one kernel over all grid points and time levels (the .data arrays include the leapfrog's steps)
    launch!(architecture(V), LinearWorkOrder, (length(V),), sea_ice_filter_kernel!, V, ℵ, sst, land_fraction, length(land_fraction), params)
    return nothing
end

@kernel inbounds = true function sea_ice_filter_kernel!(V, ℵ, sst, land_fraction, npoints, params)
    k = @index(Global, Linear)
    (; has_sst, interactive, heat_capacity, Δt, ρL, T_f, γ, h_thin, h_pack) = params
    v = V[k]
    z = zero(v)

    if has_sst && land_fraction[mod1(k, npoints)] < 1   # at least partially ocean
        T₀ = sst[k]
        T = T₀
        ΔT = z      # the SST change [K] summed separately, its small terms would round away in T

        # 1. top melt beyond the ice present (v < 0): that heat warms an interactive ocean instead
        if interactive
            warming = ρL * max(-v, z) / heat_capacity
            T += warming
            ΔT += warming
        end
        v = max(v, z)

        # 2. freezing: the ocean's heat deficit below freezing becomes ice
        heat_deficit = heat_capacity * max(T_f - T, z)     # [J/m²]
        if interactive
            # the ocean pays for the ice and returns to freezing, no upper bound (the ice thickens)
            v_old = v
            v += heat_deficit / ρL
            T += heat_deficit / heat_capacity
            ΔT += ρL * (v - v_old) / heat_capacity    # for the ice as stored, also rounded (Float32)
        else
            # a prescribed SST stays below freezing: the deficit sets a minimum volume, it does not accumulate
            # every time step (which would make the growth rate depend on the time step), at most to full cover
            v = max(v, min(heat_deficit / ρL, h_pack))
        end

        # 3. bottom melt: a basal flux γ (T - T_f) per ice area above freezing (Maykut and McPhee, 1995, as in
        # Icepack) melts ice, limited to the ice present, the ocean pays for it
        ΔV = min(γ * sea_ice_concentration(v, h_thin, h_pack) * max(T - T_f, z) * Δt / ρL, v)
        v_old = v
        v -= ΔV

        if interactive
            # the ocean pays for the ice as melted (also rounded, Float32). Near freezing that payment can be below
            # one step of the SST (Float32: 3e-5 K) and round away, so the ice volume is corrected by the SST change
            # that actually happened: the ice melts (or freezes) only as much as the SST pays for, and the energy
            # C·SST - ρL·V is kept up to the far finer rounding of V. Without ice left the SST keeps its rounding
            # (at most half a step of the SST), no ice is made from it
            ΔT -= ρL * (v_old - v) / heat_capacity
            T_new = T₀ + ΔT
            v = ifelse(v > z, max(v + heat_capacity * ((T_new - T₀) - ΔT) / ρL, z), v)
            sst[k] = T_new
        end
    end

    v = max(v, z)
    V[k] = v
    ℵ[k] = sea_ice_concentration(v, h_thin, h_pack)
end

"""$(TYPEDSIGNATURES)
Heat capacity per area [J/m²/K] of the ocean with which `sea_ice` freezes and melts. That of the mixed layer for a
`SlabOcean`, otherwise `prescribed_ocean_heat_capacity` of the sea ice model."""
ocean_heat_capacity(ocean, sea_ice::ThermodynamicSeaIce) =
    hasproperty(ocean, :heat_capacity_mixed_layer) ? ocean.heat_capacity_mixed_layer : sea_ice.prescribed_ocean_heat_capacity

"""$(TYPEDSIGNATURES)
Bottom melt coefficient `γ = ρ_w c_w c_h u*` [W/m²/K] of `sea_ice`, the ice-ocean heat flux per ice area and Kelvin
above freezing (McPhee, 1992; Maykut and McPhee, 1995), as in Icepack (`icepack_therm_vertical.F90`), with the
`basal_heat_transfer_coefficient` c_h, the `ocean_friction_velocity` u* (fixed, SpeedyWeather has no ocean currents)
and the density and specific heat capacity of sea water ρ_w c_w of a `SlabOcean` (otherwise 1000 kg/m³ and
4184 J/kg/K). About 125 W/m²/K with the defaults."""
function basal_melt_coefficient(ocean, sea_ice::ThermodynamicSeaIce)
    ρc = hasproperty(ocean, :density) && hasproperty(ocean, :specific_heat_capacity) ?
        ocean.density * ocean.specific_heat_capacity : 1000 * 4184
    return ρc * sea_ice.basal_heat_transfer_coefficient * sea_ice.ocean_friction_velocity
end

"""$(TYPEDSIGNATURES)
`ThermodynamicSeaIce` in the longwave radiation: the ocean part of grid point `ij` is split into sea ice
(concentration ℵ) and open water, the ice emitting at its surface temperature `T_i` of the previous sea ice time step
(see `sea_ice_surface_temperature!`). Returns the sea surface temperature, ℵ and `T*⁴ = (1 - ℵ) sst⁴ + ℵ T_i⁴`, so
that `emissivity * σ * T*⁴` is exactly the emission of the open water and the ice together."""
@propagate_inbounds function ocean_surface_emission(ij, vars, sst, sea_ice::ThermodynamicSeaIce, scheme, model)
    ts = time_stepper(model.time_stepping, :ocean)
    sea_surface_temperature = sst[ij]
    ℵ = get_prognostic_step(vars.prognostic.ocean.sea_ice_concentration, ts, scheme)[ij]
    T_i = vars.prognostic.ocean.sea_ice_surface_temperature[ij]

    # mean emission of open water and ice: the fourth power of the flux-equivalent temperature
    sea_surface_temperature² = sea_surface_temperature * sea_surface_temperature    # ^4 is expensive on GPUs
    T_i² = T_i * T_i
    temperature⁴ = (1 - ℵ) * sea_surface_temperature² * sea_surface_temperature² + ℵ * T_i² * T_i²
    return (; sea_surface_temperature, sea_ice_concentration = ℵ, temperature⁴)
end

"""$(TYPEDSIGNATURES)
Emissivity of the ocean surface (open water and sea ice) [1] in the longwave radiation of `model`, with which the
sea ice surface energy balance emits (see `sea_ice_surface_temperature!`), so that it emits what the radiation
takes from the surface. Zero for longwave schemes without surface emission (e.g. `UniformCooling`)."""
ocean_emissivity(model::AbstractModel) = hasproperty(model, :radiation) ? ocean_emissivity(model.radiation) : 0
ocean_emissivity(radiation::Radiation) = ocean_emissivity(radiation.longwave)
ocean_emissivity(longwave::JeevanjeeRadiation) = longwave.emissivity_ocean
ocean_emissivity(longwave::OneBandLongwave) = ocean_emissivity(longwave.radiative_transfer)
ocean_emissivity(longwave::OneBandLongwaveRadiativeTransfer) = longwave.emissivity_ocean
ocean_emissivity(scheme) = 0

# SEA ICE IN THE DRAG, see `BulkRichardsonDrag` and `ConstantDrag` in surface_fluxes/drag.jl

"""$(TYPEDSIGNATURES)
Bulk Richardson number and drag over the sea ice part of grid point `ij` for `ThermodynamicSeaIce`: the bulk
Richardson number (Frierson et al., 2006, eq. 15) from the ice surface temperature `T_i` and the saturation humidity
at `T_i`, and the drag coefficients for heat and humidity (eqs. 12-14) with the ice `roughness_length` (as the
momentum, heat and humidity roughness inside these coefficients), stored for the surface fluxes. The momentum drag over
the ice stays that of open water. Returns the bulk Richardson number of the ocean part, the mean of
open water (`Ri_water`) and ice weighted by the concentration. Other sea ice models return `Ri_water`."""
@propagate_inbounds function sea_ice_drag!(ij, vars, sea_ice::ThermodynamicSeaIce, Ri_water, z, ΔΦ₀, drag::BulkRichardsonDrag, model)
    (; atmosphere, time_stepping) = model
    cₚ = atmosphere.heat_capacity
    temperature = get_prognostic_step(vars.grid.temperature, time_stepping, drag)
    NF = eltype(temperature)
    surface = size(temperature, 2)                  # surface index = nlayers
    ℵ = vars.prognostic.ocean.sea_ice_concentration[ij]
    T_i = vars.prognostic.ocean.sea_ice_surface_temperature[ij]
    Vₛ = vars.parameterizations.surface_wind_speed[ij]
    pₛ = vars.parameterizations.surface_pressure[ij]

    # virtual dry static energy of the lowermost layer and of the ice surface, saturated at T_i
    has_humidity = haskey(vars.grid, :humidity)
    q = has_humidity ? get_prognostic_step(vars.grid.humidity, time_stepping, drag)[ij, surface] : zero(NF)
    Θ₁ = cₚ * virtual_temperature(temperature[ij, surface], q, atmosphere) + ΔΦ₀
    q_ice = has_humidity ? saturation_humidity(T_i, pₛ, atmosphere) : zero(NF)
    Θ₀ = cₚ * virtual_temperature(T_i, q_ice, atmosphere)
    Ri_ice = ΔΦ₀ * (Θ₁ - Θ₀) / (Θ₀ * Vₛ^2)

    Ri_cutoff = drag.Richardson_cutoff
    stability = (1 - clamp(Ri_ice, 0, Ri_cutoff) / Ri_cutoff)^2
    z₀ = sea_ice.roughness_length
    C = neutral_transfer_coefficient(z, z₀, z₀, drag.von_Karman)
    vars.parameterizations.ocean.sea_ice_drag_heat[ij] = max(drag.drag_min, C * stability)
    vars.parameterizations.ocean.sea_ice_drag_humidity[ij] = max(drag.drag_min, C * stability)
    return (1 - ℵ) * Ri_water + ℵ * Ri_ice
end

# constant drag: the ocean's drag over the ice too
@propagate_inbounds function sea_ice_drag!(ij, vars, ::ThermodynamicSeaIce, Ri_water, z, ΔΦ₀, drag::ConstantDrag, model)
    vars.parameterizations.ocean.sea_ice_drag_heat[ij] = drag.ocean_drag
    vars.parameterizations.ocean.sea_ice_drag_humidity[ij] = drag.ocean_drag
    return Ri_water
end

"""$(TYPEDSIGNATURES)
Surface temperature [K] of the ocean part of grid point `ij` with sea surface temperature `sst`: with a sea ice
surface temperature `T_i` (`ThermodynamicSeaIce`) the mean `(1 - ℵ) sst + ℵ T_i` of open water and ice, otherwise
`sst`. For the skin temperature of the boundary layer."""
@propagate_inbounds function ocean_skin_temperature(ij, vars, sst)
    haskey(vars.prognostic.ocean, :sea_ice_surface_temperature) || return sst      # compile-time
    ℵ = vars.prognostic.ocean.sea_ice_concentration[ij]
    return (1 - ℵ) * sst + ℵ * vars.prognostic.ocean.sea_ice_surface_temperature[ij]
end

# SEA ICE IN THE SURFACE FLUXES, see `SurfaceOceanHeatFlux` and `SurfaceOceanHumidityFlux`

"""$(TYPEDSIGNATURES)
Turbulent flux over the ocean part of a grid point with `ThermodynamicSeaIce`, tiled into open water (1 - ℵ) and
ice (ℵ), each from its own surface value (`water_surface`, `ice_surface`) and conductance (`ρ C V` of open water and
ice), towards the air value `air`, as in the IFS (CY50R1 Part IV Sec. 8.2.3 and eq. 8.25). Returns the flux and the
conductance of the ocean part, both the mean over open water and ice."""
@inline function tiled_flux(ℵ, water_conductance, water_surface, ice_conductance, ice_surface, air)
    flux = (1 - ℵ) * water_conductance * (water_surface - air) + ℵ * ice_conductance * (ice_surface - air)
    conductance = (1 - ℵ) * water_conductance + ℵ * ice_conductance
    return flux, conductance
end
