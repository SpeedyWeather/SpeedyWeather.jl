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

export SeasonalSeaIceClimatology

"""
Seasonal sea ice climatology that reads monthly sea ice concentration fields from file,
interpolates them in time on every time step and writes them to the prognostic variables,
the sea ice counterpart of `SeasonalOceanClimatology`. To be created like

    sea_ice = SeasonalSeaIceClimatology(spectral_grid)

The concentration is prescribed only: freezing and melting do not exchange heat with the ocean,
and the sea surface temperature under the ice is not constrained. With a prescribed sea surface
temperature (e.g. `SeasonalOceanClimatology`) this makes no difference. With a `SlabOcean` the seasonal
latent heat of freezing and melting is not exchanged, and its sea surface temperature can drop
below freezing under the ice. Points without data in the file (land, and ocean without any data
nearby) have no ice. Fields and options are
$(TYPEDFIELDS)"""
@kwdef struct SeasonalSeaIceClimatology{Grid, GridVariable3D} <: AbstractPrescribedSeaIce
    "Grid used for the model"
    grid::Grid

    "[OPTION] Filename of the sea ice concentration"
    file::String = "sea_ice.nc"

    "[OPTION] Path to the sea ice concentration file"
    path::String = joinpath("data", "boundary_conditions", file)

    "[OPTION] Flag to load the file from SpeedyWeatherAssets (true) or locally (false)"
    from_assets::Bool = true

    "[OPTION] SpeedyWeatherAssets version number"
    version::VersionNumber = DEFAULT_ASSETS_VERSION

    "[OPTION] Variable name in netcdf file"
    varname::String = "sic"

    "[OPTION] Grid the sea ice concentration file comes on"
    FieldType::Type{<:AbstractField} = FullGaussianField

    # to be filled from file
    "[DERIVED] Monthly sea ice concentration [1], interpolated onto Grid"
    monthly_concentration::GridVariable3D = zeros(GridVariable3D, grid, 12)
end

# generator function
function SeasonalSeaIceClimatology(SG::SpectralGrid; kwargs...)
    (; GridVariable3D, grid) = SG
    return SeasonalSeaIceClimatology{typeof(grid), GridVariable3D}(; grid, kwargs...)
end

# a core component of the model, passed on to (GPU) kernels, which only dispatch on the type of the sea ice:
# leave the climatology and the file options (not isbits) behind
Adapt.adapt_structure(to, ::SeasonalSeaIceClimatology) = PrescribedSeaIce()

function initialize!(sea_ice::SeasonalSeaIceClimatology, model::PrimitiveEquation)
    (; monthly_concentration) = sea_ice

    concentration = get_asset(
        sea_ice.path;
        from_assets = sea_ice.from_assets,
        name = sea_ice.varname,
        ArrayType = sea_ice.FieldType,
        FileFormat = NCDataset,
        version = sea_ice.version
    )

    # transfer to architecture of model if needed, in the model's precision to interpolate in it,
    # as for the SeasonalOceanClimatology
    NF = eltype(monthly_concentration)
    concentration = on_architecture(
        model.architecture,
        Field(convert.(NF, concentration.data), concentration.grid, concentration.dims)
    )

    @boundscheck fields_match(monthly_concentration, concentration, vertical_only = true) ||
        throw(DimensionMismatch(monthly_concentration, concentration))

    # create interpolator from grid in file to grid used in model, NaNs (no data) are not used
    interp = RingGrids.interpolator(monthly_concentration, concentration, NF = Float32)
    @maybe_jit model.architecture RingGrids.interpolate_ignoring_nan!(monthly_concentration, concentration, interp)

    # no ice where there's no data nearby (NaN), over land, and clamp to [0, 1] as the
    # interpolation can overshoot slightly, broadcast instead of logical indexing (Reactant)
    mc = monthly_concentration.data
    mc .= ifelse.(isnan.(mc), zero(NF), mc)
    mask!(monthly_concentration, model.land_sea_mask, :land; masked_value = 0)
    mc .= max.(min.(mc, one(NF)), zero(NF))

    return nothing
end

# initial conditions for the sea ice are just a "timestep" of the climatology
initialize!(vars::Variables, sea_ice::SeasonalSeaIceClimatology, model) = timestep!(vars, sea_ice, model)

function timestep!(
        vars::Variables,
        sea_ice::SeasonalSeaIceClimatology,
        model::PrimitiveEquation,
    )
    (; monthly_concentration) = sea_ice
    (; sea_ice_concentration) = vars.prognostic.ocean
    NF = eltype(sea_ice_concentration)
    this_month, next_month, weight = monthly_interpolation(vars.prognostic.clock.time, NF)

    launch!(
        architecture(sea_ice_concentration), ArrayWorkOrder, size(sea_ice_concentration),
        interpolate_monthly_climatology_kernel!,
        sea_ice_concentration, monthly_concentration, weight, this_month, next_month
    )

    # the linear interpolation in time can round to just above 1
    ℵ = sea_ice_concentration.data
    ℵ .= max.(min.(ℵ, one(NF)), zero(NF))
    return nothing
end

export ThermodynamicSeaIce

"""Thermodynamic sea ice model with the sea ice volume per unit ocean area `V` [m] and the sea ice concentration ℵ
as prognostic variables, as in the two-level model of Hibler (1979): ice frozen in open water (approximated as the freezing beyond the growth at the base) closes it, making new ice of the
`lead_closing_thickness` h₀, `Δℵ = ΔV_open/h₀` (at most the open water), ice grown at the base by the heat conducted
through the ice thickens it at constant concentration, and melting removes area as
`dℵ/dV = ℵ/(2V)` (ice thicknesses spread evenly between zero and twice the mean), integrated exactly over a time
step, `ℵ_new = ℵ sqrt(V_new/V_old)`. The ice thickness is `h = V/ℵ`. Heat is conducted through the ice (zero-layer
model of Semtner, 1976), `F_c = k (T_f - T_i) / h`. The ice surface temperature `T_i` is a prognostic variable solved
in the sea ice time step from the ice surface energy balance with radiation, conduction and the sensible and latent
heat exchange with the air (see `sea_ice_surface_balance`). Radiation, surface fluxes and drag of the next time step
use it. Freezing, bottom melt and top melt all change `V` by the energy they use, applied after the time step
(`filter!`), so that the ocean heat content minus the latent heat stored in sea ice is conserved.
Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct ThermodynamicSeaIce{NF} <: AbstractDynamicSeaIce
    "[OPTION] Freezing temperature of sea water [K]"
    @param freezing_temperature::NF = 273.15 - 1.8 (bounds = Positive,)

    "[OPTION] Melting temperature of the sea ice surface, upper bound of the ice surface temperature [K]"
    @param melting_temperature::NF = 273.15 (bounds = Positive,)

    "[OPTION] Lower bound of the ice surface temperature [K], guards the balance against unphysical inputs"
    @param minimum_temperature::NF = 150 (bounds = Positive,)

    # about half of that of pure sea ice (≈2 W/m/K): the snow on the ice, which isn't represented, insulates it
    "[OPTION] Effective thermal conductivity of sea ice including its snow cover [W/m/K]"
    @param conductivity::NF = 1 (bounds = Positive,)

    "[OPTION] Thickness of new ice closing open water [m], the lead closing parameter h₀ of Hibler (1979)"
    @param lead_closing_thickness::NF = 0.5 (bounds = Positive,)

    "[OPTION] Lower bound of the ice thickness `V/ℵ` for the conduction through the ice [m], the minimum ice thickness of SI3 (Vancoppenolle et al., 2023)"
    @param minimum_thickness::NF = 0.1 (bounds = Positive,)

    "[OPTION] Thickness of ice given by a concentration only (initial conditions) and the most a prescribed SST freezes [m], the fixed sea ice thickness of the IFS"
    @param initial_thickness::NF = 1.5 (bounds = Positive,)

    "[OPTION] Density of sea ice [kg/m³]"
    @param density::NF = 917 (bounds = Positive,)

    "[OPTION] Latent heat of fusion of sea ice [J/kg]"
    @param latent_heat_fusion::NF = 3.34e5 (bounds = Positive,)

    "[OPTION] Heat transfer coefficient of the ocean boundary layer under the ice for bottom melt [1], Maykut and McPhee (1995), as Icepack"
    @param basal_heat_transfer_coefficient::NF = 0.006 (bounds = Nonnegative,)

    "[OPTION] Friction velocity of the ocean under the ice for bottom melt [m/s], fixed (no ocean currents), typical of those observed under Arctic sea ice (McPhee et al., 2008; Peterson et al., 2017)"
    @param ocean_friction_velocity::NF = 0.005 (bounds = Nonnegative,)

    "[OPTION] Roughness length of the ice surface for heat and humidity [m], IFS CY50R1 Part 4 Sec. 3.2.4"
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
    return (
        # volume and concentration (Hibler, 1979) are both state carried from step to step and restarted; they change
        # only by exact adjustments after the time step (filter!), so without tendencies
        PrognosticVariable(:sea_ice_volume, OceanXYT(pg), namespace = :ocean, desc = "Sea ice volume per unit ocean area", units = "m"),
        PrognosticVariable(:sea_ice_concentration, OceanXYT(pg), namespace = :ocean, desc = "Sea ice concentration", units = "1"),
        # solved in the sea ice time step, read by the next step's radiation, drag and surface fluxes (no tendency)
        PrognosticVariable(:sea_ice_surface_temperature, GridXY(), namespace = :ocean, desc = "Sea ice surface temperature", units = "K"),
        # the drag over the ice part (the same for heat and humidity) from the drag for the surface fluxes; the ice
        # surface balance recomputes the damped exchange with the air from it (see `sea_ice_conductance`)
        ParameterizationVariable(:sea_ice_drag, Grid2D(), namespace = :ocean, desc = "Boundary layer drag coefficient for heat and humidity over sea ice", units = "1"),
        # written by the ice surface balance, used by the slab ocean and the ice volume in the same time step
        ParameterizationVariable(:sea_ice_top_melt, Grid2D(), namespace = :ocean, desc = "Heat flux melting sea ice at its surface, per ocean area", units = "W/m^2"),
    )
end

"""$(TYPEDSIGNATURES)
Sea ice thickness [m] `h = V/ℵ` of the ice volume per unit ocean area `V` [m] at concentration `ℵ`, at least
`h_min` (`minimum_thickness`), also without ice. Branch-free, no division by zero.
The denominator is bounded with `max`: a guard `ifelse(ℵ > 0, ℵ, 1)` can be removed by the compiler where the result is
only used for `ℵ > 0`, and gave NaN gradients with Reactant at points without ice."""
@inline sea_ice_thickness(V, ℵ, h_min) = max(ifelse(ℵ > 0, V, zero(V)) / max(ℵ, sqrt(floatmin(ℵ))), h_min)

"""$(TYPEDSIGNATURES)
Sea ice concentration after freezing `ΔV` [m] of ice volume per unit ocean area, closing open water with new ice of
thickness `h₀` (`lead_closing_thickness`, Hibler 1979), `ℵ + ΔV/h₀`, at most full cover. Melting (`ΔV < 0`) does not
change the concentration here, see `melt_concentration`."""
@inline lead_closing(ℵ, ΔV, h₀) = ℵ + min(max(ΔV, zero(ΔV)) / h₀, 1 - ℵ)

"""$(TYPEDSIGNATURES)
Sea ice concentration after melting from volume `V_old` to `V_new` [m] (per unit ocean area): Hibler's (1979) melt
term `dℵ/dV = ℵ/(2V)` integrated, `ℵ sqrt(V_new/V_old)`, i.e. `V/ℵ²` stays constant. Never increases the
concentration, zero without ice left. Branch-free, no division by zero."""
@inline function melt_concentration(ℵ, V_new, V_old)
    ratio = ifelse(V_old > 0, V_new, zero(V_new)) / ifelse(V_old > 0, V_old, one(V_old))
    return ℵ * sqrt(clamp(ratio, zero(ratio), one(ratio)))
end

"""$(TYPEDSIGNATURES)
Sea ice concentration consistent with the ice volume `V`: zero without ice, at most one, and for ice without a
concentration (e.g. a volume set alone) that of ice of thickness `h_init` (`initial_thickness`)."""
@inline consistent_concentration(ℵ, V, h_init) =
    ifelse(V > 0, ifelse(ℵ > 0, min(ℵ, one(ℵ)), min(V / h_init, one(V))), zero(ℵ))

"""$(TYPEDSIGNATURES)
Ice surface temperature `T_i` [K] from the surface energy balance of zero-layer sea ice (Semtner, 1976), with the
sensible and latent heat exchange with the air from the ice surface temperature (as each surface tile in the IFS,
CY50R1 Part 4 eq. 8.25)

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

# initialize the ice volume from the concentration (zero unless set before) after the ocean initial conditions, as
# ice of `initial_thickness`
function initialize!(vars::Variables, sea_ice::ThermodynamicSeaIce, model::PrimitiveEquation)
    V = vars.prognostic.ocean.sea_ice_volume.data
    ℵ = vars.prognostic.ocean.sea_ice_concentration.data
    NF = eltype(V)
    h_init = convert(NF, sea_ice.initial_thickness)
    ocean = model.land_sea_mask.land_fraction.data .< 1     # at least partially ocean
    ℵ .= ifelse.(ocean, clamp.(ℵ, zero(NF), one(NF)), zero(NF))
    V .= ℵ .* h_init
    # ice starts at freezing (a restart file overwrites this afterwards)
    vars.prognostic.ocean.sea_ice_surface_temperature.data .= sea_ice.freezing_temperature
    return nothing
end

function timestep!(vars::Variables, sea_ice::ThermodynamicSeaIce, model::PrimitiveEquation)
    # the ice surface balance (ice surface temperature, top melt) after this step's radiation and fluxes; the top melt
    # is paid by the slab ocean in this step and removed from the ice volume after the time step (filter!)
    sea_ice_surface_temperature!(vars, sea_ice, model)
    return nothing
end

"""$(TYPEDSIGNATURES)
Solve the ice surface energy balance (`sea_ice_surface_balance`) where there is sea ice, with this time step's
absorbed shortwave (ice albedo) and downward longwave radiation and the exchange with the air of the surface fluxes,
starting from the previous time step's ice surface temperature. Writes the ice surface temperature, which the
radiation, drag and fluxes of the next time step use, and the top melt (per ocean area), which the slab ocean (in this time step) and the
ice volume (after it, see `filter!`) use. Without ice the ice surface temperature is reset to freezing,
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

    # the ice albedo of ocean albedos with sea ice (OceanSeaIceAlbedo, JinOceanAlbedo, a constant of the scheme, not
    # stored per grid point), else the ocean albedo the shortwave radiation used over the ice; without radiation or
    # surface fluxes these terms are zero
    albedo_ice = hasproperty(model, :albedo) ? sea_ice_albedo(model.albedo) : nothing
    albedo = isnothing(albedo_ice) ? (haskey(ocean, :albedo) ? ocean.albedo : nothing) : convert(NF, albedo_ice)
    shortwave_down = haskey(parameterizations, :surface_shortwave_down) ? parameterizations.surface_shortwave_down : nothing
    longwave_down = haskey(parameterizations, :surface_longwave_down) ? parameterizations.surface_longwave_down : nothing
    air_temperature = haskey(parameterizations, :surface_air_temperature) ? parameterizations.surface_air_temperature : nothing
    # the exchange with the air over the ice as the ocean heat and humidity fluxes used it in this time step,
    # recomputed from their drag, density and wind (zero without such a flux)
    heat_flux = hasproperty(model, :surface_heat_flux) ? ocean_surface_flux(model.surface_heat_flux) : nothing
    humidity_flux = hasproperty(model, :surface_humidity_flux) ? ocean_surface_flux(model.surface_humidity_flux) : nothing
    # the lowermost layer's humidity that the ocean humidity flux used in this time step (the same step, chosen by
    # that flux as in surface_humidity_flux!), zero without humidity
    air_humidity = haskey(vars.grid, :humidity) && !isnothing(humidity_flux) ?
        get_prognostic_step(vars.grid.humidity, model.time_stepping, humidity_flux) : nothing
    drag_heat = haskey(ocean, :boundary_layer_drag_heat) ? ocean.boundary_layer_drag_heat : nothing
    drag_humidity = haskey(ocean, :boundary_layer_drag_humidity) ? ocean.boundary_layer_drag_humidity : nothing
    drag_ice = haskey(ocean, :sea_ice_drag) ? ocean.sea_ice_drag : nothing
    air_density = haskey(parameterizations, :surface_air_density) ? parameterizations.surface_air_density : nothing
    wind_speed = haskey(parameterizations, :surface_wind_speed) ? parameterizations.surface_wind_speed : nothing
    # the concentration the fluxes used (each indexed by ij, the first time level)
    flux_concentration = vars.prognostic.ocean.sea_ice_concentration

    params = (;
        ϵσ = convert(NF, ocean_emissivity(model) * model.atmosphere.stefan_boltzmann),
        cₚ = convert(NF, model.atmosphere.heat_capacity),
        Lᵥ = convert(NF, latent_heat_condensation(model.atmosphere)),
        conductivity = convert(NF, sea_ice.conductivity),
        h_min = convert(NF, sea_ice.minimum_thickness),
        T_f = convert(NF, sea_ice.freezing_temperature),
        T_min = convert(NF, sea_ice.minimum_temperature),
        T_m = convert(NF, sea_ice.melting_temperature),
        nsteps = sea_ice.newton_steps,
        surface = model.geometry.nlayers,       # the lowermost layer, as for the surface fluxes
    )

    launch!(
        architecture(T_ice), LinearWorkOrder, size(T_ice), sea_ice_surface_kernel!,
        T_ice, ocean.sea_ice_top_melt, ℵ, V, model.land_sea_mask.land_fraction,
        albedo, shortwave_down, longwave_down, air_temperature, air_humidity, parameterizations.surface_pressure,
        heat_flux, humidity_flux, flux_concentration, drag_heat, drag_humidity, drag_ice, air_density, wind_speed,
        model, params,
    )
    return nothing
end

@kernel inbounds = true function sea_ice_surface_kernel!(
        T_ice, top_melt, ℵ, V, land_fraction, albedo, shortwave_down, longwave_down,
        air_temperature, air_humidity, surface_pressure,
        heat_flux, humidity_flux, flux_concentration, drag_heat, drag_humidity, drag_ice, air_density, wind_speed,
        model, params,
    )
    ij = @index(Global, Linear)     # every grid point ij
    (; ϵσ, cₚ, Lᵥ, conductivity, h_min, T_f, T_min, T_m, nsteps, surface) = params
    concentration = ℵ[ij]

    if land_fraction[ij] < 1 && concentration > 0      # sea ice
        absorbed_radiation = (1 - value_or_zero(albedo, ij)) * value_or_zero(shortwave_down, ij) + value_or_zero(longwave_down, ij)
        conductance = conductivity / sea_ice_thickness(V[ij], concentration, h_min)
        pₛ = surface_pressure[ij]
        heat_conductance = sea_ice_conductance(
            heat_flux, flux_concentration[ij], drag_heat, drag_ice, air_density, wind_speed, land_fraction[ij], pₛ, ij, model
        )
        humidity_conductance = sea_ice_conductance(
            humidity_flux, flux_concentration[ij], drag_humidity, drag_ice, air_density, wind_speed, land_fraction[ij], pₛ, ij, model
        )
        T, F_c, surplus = sea_ice_surface_balance(
            absorbed_radiation, conductance, ϵσ, cₚ * heat_conductance, Lᵥ * humidity_conductance,
            value_or_zero(air_temperature, ij), value_or_zero(air_humidity, ij, surface), pₛ, model.atmosphere, T_f, T_min,
            T_m, T_ice[ij], nsteps,
        )
        T_ice[ij] = T
        top_melt[ij] = concentration * surplus          # [W/m²] per ocean area, melts ice at the top
    else
        T_ice[ij] = T_f                                 # new ice starts at freezing
        top_melt[ij] = 0
    end
end

# the ocean part of a surface flux (e.g. `SurfaceOceanHeatFlux` of `SurfaceHeatFlux`), nothing without one;
# the caller picks the flux with a literal property name so that its type is inferred (no runtime dispatch)
ocean_surface_flux(flux) = hasproperty(flux, :ocean) ? flux.ocean : nothing

"""$(TYPEDSIGNATURES)
Damped exchange [kg/m²/s] with the air over the sea ice part of grid point `ij`, `ρ C V₀` times the damping of the
surface flux, as the ocean heat or humidity flux `flux` (`SurfaceOceanHeatFlux`, `SurfaceOceanHumidityFlux`) used it in
this time step for the tiled flux (open water with drag `drag_ocean`, ice with `drag_ice`, concentration `ℵ`), for the
ice surface balance. Recomputed rather than stored, it is the same as the flux's. Zero for other fluxes."""
@propagate_inbounds function sea_ice_conductance(
        flux::Union{SurfaceOceanHeatFlux, SurfaceOceanHumidityFlux}, ℵ, drag_ocean, drag_ice, air_density, wind_speed,
        land_fraction, pₛ, ij, model
    )
    ρ = air_density[ij]
    V₀ = wind_speed[ij]
    # as in surface_heat_flux! and surface_humidity_flux! of the ocean, same operations (bitwise the same exchange)
    conductance_ocean = ρ * ifelse(flux.use_boundary_layer_drag, drag_ocean[ij], flux.drag) * V₀
    conductance_ice = ρ * ifelse(flux.use_boundary_layer_drag, drag_ice[ij], flux.drag) * V₀
    conductance = (1 - ℵ) * conductance_ocean + ℵ * conductance_ice
    damping = surface_flux_damping(flux.time_integration, (1 - land_fraction) * conductance, pₛ, model)
    return conductance_ice * damping
end
sea_ice_conductance(flux, args...) = false      # strong zero: no such flux, no exchange

# value of an optional field at ij, zero (strong) without that field, a number (e.g. the ice albedo) everywhere
@inline value_or_zero(field, ij) = field[ij]
@inline value_or_zero(::Nothing, ij) = false
@inline value_or_zero(x::Number, ij) = x
@inline value_or_zero(field, ij, k) = field[ij, k]       # of layer k
@inline value_or_zero(::Nothing, ij, k) = false

# applied after the time step: the ice melts at its top, the ocean freezes ice or melts it from below, all as exact
# energy adjustments, the concentration following Hibler (1979)
function Base.filter!(vars::Variables, sea_ice::ThermodynamicSeaIce, model::PrimitiveEquation)
    V = vars.prognostic.ocean.sea_ice_volume.data
    ℵ = vars.prognostic.ocean.sea_ice_concentration.data
    NF = eltype(V)
    land_fraction = model.land_sea_mask.land_fraction.data
    nlevels = length(V) ÷ length(land_fraction)     # time levels of the ocean (1 with EulerForward, the default)

    # only an interactive ocean (with an SST tendency) pays and receives the latent heat; a prescribed ocean has no
    # ocean tendencies at all
    has_sst = haskey(vars.prognostic.ocean, :sea_surface_temperature)
    interactive = has_sst && haskey(vars.tendencies, :ocean) && haskey(vars.tendencies.ocean, :sea_surface_temperature)
    sst = has_sst ? vars.prognostic.ocean.sea_surface_temperature.data : V    # V as a placeholder, not used without SST
    heat_capacity = interactive ? ocean_heat_capacity(model.ocean, sea_ice) : sea_ice.prescribed_ocean_heat_capacity

    # per time level: a leapfrogged ocean steps each of its two levels over 2Δt every other step, so every level
    # (all adjusted here, every step) changes by Δt per step, which the ocean pays for on average
    Δt = time_step(model.time_stepping, :ocean, vars.prognostic.clock) / nlevels
    ρL = sea_ice.density * sea_ice.latent_heat_fusion           # [J/m³] latent heat stored per ice volume
    # constant factors computed once, not divided by at every grid point
    params = (;
        has_sst,
        interactive,
        Δt_ρL = convert(NF, Δt / ρL),                           # [m³/J] ice volume per heat over a time step
        C_ρL = convert(NF, heat_capacity / ρL),                 # [m/K] ice volume per Kelvin of ocean heat
        ρL_C = convert(NF, ρL / heat_capacity),                 # [K/m] ocean Kelvin per ice volume
        T_f = convert(NF, sea_ice.freezing_temperature),
        γΔt_ρL = convert(NF, basal_melt_coefficient(model.ocean, sea_ice) * Δt / ρL),
        kΔt_ρL = convert(NF, sea_ice.conductivity * Δt / ρL),
        h₀ = convert(NF, sea_ice.lead_closing_thickness),
        h_init = convert(NF, sea_ice.initial_thickness),
        h_min = convert(NF, sea_ice.minimum_thickness),
    )
    top_melt = vars.parameterizations.ocean.sea_ice_top_melt
    T_ice = vars.prognostic.ocean.sea_ice_surface_temperature

    # one kernel over all grid points and time levels (the .data arrays include the leapfrog's steps)
    launch!(architecture(V), ArrayWorkOrder, size(V), sea_ice_filter_kernel!, V, ℵ, sst, top_melt, T_ice, land_fraction, params)
    return nothing
end

@kernel inbounds = true function sea_ice_filter_kernel!(V, ℵ, sst, top_melt, T_ice, land_fraction, params)
    ij, l = @index(Global, NTuple)      # grid point ij, time level l
    (; has_sst, interactive, Δt_ρL, C_ρL, ρL_C, T_f, γΔt_ρL, kΔt_ρL, h₀, h_init, h_min) = params
    v = V[ij, l]
    a = ℵ[ij, l]
    z = zero(v)

    ocean = land_fraction[ij] < 1           # at least partially ocean

    # ice given by a concentration only or by a volume only (set or restarted after initialization) is made ice of
    # initial_thickness, as in the initial conditions (that latent heat is part of the initial state, not paid by the
    # ocean); never reached otherwise, as volume and concentration below are zero or nonzero together
    a = ifelse(ocean, clamp(a, z, one(a)), z)
    v = ifelse(ocean & (v == z) & (a > z), a * h_init, v)
    a = ifelse(ocean & (a == z) & (v > z), min(v / h_init, one(a)), a)

    # the ice volume grown at the base in this time step by the heat conducted through the ice (Semtner, 1976), at the
    # ice surface temperature of this time step, which the ocean pays as part of the fluxes from the ice
    conductive_growth = a * kΔt_ρL * max(T_f - T_ice[ij], z) / sea_ice_thickness(v, a, h_min)

    # 0. top melt from the ice surface balance of this time step (paid by the ocean in it), the area shrinking by
    # Hibler's melt law
    if ocean
        v_old = v
        v -= top_melt[ij] * Δt_ρL
        a = melt_concentration(a, max(v, z), v_old)
    end

    # a prescribed SST has no time levels (only the ice has them under a leapfrogged ocean), so read its only one
    l_sst = min(l, size(sst, 2))

    if has_sst && ocean
        T₀ = sst[ij, l_sst]
        T = T₀
        ΔT = z      # the SST change [K] summed separately, its small terms would round away in T

        # 1. top melt beyond the ice present (v < 0): that heat warms an interactive ocean instead
        if interactive
            warming = max(-v, z) * ρL_C
            T += warming
            ΔT += warming
        end
        v = max(v, z)

        # 2. freezing: the ocean's heat deficit below freezing becomes ice. As in Hibler (1979) only the ice frozen in
        # open water closes it (with h₀); the part the conduction through the ice paid for grows at the base and
        # thickens the ice at constant concentration
        undercooling = max(T_f - T, z)     # [K]
        v_old = v
        if interactive
            # the ocean pays for the ice and returns to freezing, no upper bound (the ice thickens)
            v += undercooling * C_ρL
            T = max(T, T_f)          # = T + undercooling, exactly freezing (no rounding above it)
            ΔT += (v - v_old) * ρL_C    # for the ice as stored, also rounded (Float32)
            open_water_growth = max(v - v_old - conductive_growth, z)
        else
            # a prescribed SST stays below freezing: the deficit sets a minimum volume, it does not accumulate
            # every time step (which would make the growth rate depend on the time step), at most initial_thickness.
            # Nothing is conducted into a prescribed ocean, so all of it closes open water
            v = max(v, min(undercooling * C_ρL, h_init))
            open_water_growth = v - v_old
        end
        a = lead_closing(a, open_water_growth, h₀)

        # 3. bottom melt: a basal flux γ (T - T_f) per ice area above freezing (Maykut and McPhee, 1995, as in
        # Icepack) melts ice, limited to the ice present, the ocean pays for it
        ΔV = min(γΔt_ρL * a * max(T - T_f, z), v)
        v_old = v
        v -= ΔV
        v_melted = max(v, z)    # the concentration follows the melt, not the rounding correction below

        if interactive
            # the ocean pays for the ice as melted (also rounded, Float32). Near freezing that payment can be below
            # one step of the SST (Float32: 3e-5 K) and round away, so the ice volume is corrected by the SST change
            # that actually happened: the ice melts (or freezes) only as much as the SST pays for, and the energy
            # C·SST - ρL·V is kept up to the far finer rounding of V. Without ice left the SST keeps its rounding
            # (at most half a step of the SST), no ice is made from it
            ΔT -= (v_old - v) * ρL_C
            T_new = T₀ + ΔT
            v = ifelse(v > z, max(v + ((T_new - T₀) - ΔT) * C_ρL, z), v)
            sst[ij, l_sst] = T_new
        end
        a = melt_concentration(a, v_melted, v_old)
    end

    v = max(v, z)
    V[ij, l] = v
    ℵ[ij, l] = consistent_concentration(a, v, h_init)
end

"""$(TYPEDSIGNATURES)
Heat capacity per area [J/m²/K] of the ocean with which `sea_ice` freezes and melts. That of the mixed layer for a
`SlabOcean`, otherwise `prescribed_ocean_heat_capacity` of the sea ice model."""
ocean_heat_capacity(ocean, sea_ice::ThermodynamicSeaIce) =
    hasproperty(ocean, :heat_capacity_mixed_layer) ? ocean.heat_capacity_mixed_layer : sea_ice.prescribed_ocean_heat_capacity

"""$(TYPEDSIGNATURES)
Bottom melt coefficient `γ = ρ_w c_w c_h u*` [W/m²/K] of `sea_ice`, the ice-ocean heat flux per ice area and Kelvin
above freezing (Maykut and McPhee, 1995), as in Icepack (`icepack_therm_vertical.F90`), with the
`basal_heat_transfer_coefficient` c_h, the `ocean_friction_velocity` u* (fixed, SpeedyWeather has no ocean currents;
a typical observed value, McPhee et al., 2008; Peterson et al., 2017, where Icepack computes u* from the ice-ocean
stress and bounds it below by `ustar_min`)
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
    vars.parameterizations.ocean.sea_ice_drag[ij] = max(drag.drag_min, C * stability)    # heat and humidity
    return (1 - ℵ) * Ri_water + ℵ * Ri_ice
end

# constant drag: the ocean's drag over the ice too
@propagate_inbounds function sea_ice_drag!(ij, vars, ::ThermodynamicSeaIce, Ri_water, z, ΔΦ₀, drag::ConstantDrag, model)
    vars.parameterizations.ocean.sea_ice_drag[ij] = drag.ocean_drag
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
ice), towards the air value `air`, as in the IFS (CY50R1 Part 4 Sec. 8.2.3 and eq. 8.25). Returns the flux and the
conductance of the ocean part, both the mean over open water and ice."""
@inline function tiled_flux(ℵ, water_conductance, water_surface, ice_conductance, ice_surface, air)
    flux = (1 - ℵ) * water_conductance * (water_surface - air) + ℵ * ice_conductance * (ice_surface - air)
    conductance = (1 - ℵ) * water_conductance + ℵ * ice_conductance
    return flux, conductance
end
