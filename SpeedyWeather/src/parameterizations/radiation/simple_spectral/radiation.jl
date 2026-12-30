export SimpleSpectralRadiation

"""Simple Spectral Model (SSM) of longwave and shortwave radiation, with optional clouds shared by both. Gas absorption is
described by a few analytic functions of wavenumber (Williams, 2026) which are evaluated at (by default) 31 longwave and 21
shortwave wavenumbers, for the water vapor and CO₂ of the model. Translated from
[python_SSM](https://github.com/AndrewILWilliams/python_SSM). There is no ozone and
no shortwave absorption by CO₂. Used as `PrimitiveWetModel(spectral_grid; radiation = SimpleSpectralRadiation(spectral_grid))`,
replacing the default [`Radiation`](@ref). Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct SimpleSpectralRadiation{NF, L, S, C, O, RI} <: AbstractRadiation
    "[OPTION] Longwave coefficients and surface emissivities"
    @component longwave::L

    "[OPTION] Shortwave coefficients"
    @component shortwave::S

    "[OPTION] Cloud scheme, `<: AbstractShortwaveClouds`, `NoClouds` by default"
    @component clouds::C

    "[OPTION] Optical properties of clouds"
    @component cloud_optics::O

    "[OPTION] CO₂ concentration if the model has no `greenhouse_gases.co2` [ppm]"
    reference_co2::NF = DEFAULT_CO2

    "[OPTION] Time between two radiation calculations, rounded to a multiple of the time step (at least 1). In between,
    heating rates and fluxes of the last calculation are used. `Second(0)` calculates radiation on every time step"
    update_interval::Second = Hour(1)

    "[DERIVED] `update_interval` in time steps, set in `initialize!`"
    update_every_n_steps::RI = Ref(1)

    "[DERIVED] Pressure at which the absorption coefficients of lines apply [Pa]"
    reference_pressure::NF

    "[DERIVED] Reference temperature of the water vapor continuum [K]"
    continuum_temperature::NF

    "[DERIVED] Decrease of continuum absorption with temperature [1/K]"
    continuum_sensitivity::NF

    "[DERIVED] Saturation vapor pressure at `continuum_temperature` [Pa]"
    continuum_vapor_pressure::NF
end

Adapt.@adapt_structure SimpleSpectralRadiation

"""$(TYPEDSIGNATURES)
Simple Spectral Model with gas absorption from `spectroscopy`, evaluated at `number_of_wavenumbers_longwave`
and `number_of_wavenumbers_shortwave`. Clouds are off by default, use
`clouds = DiagnosticClouds(spectral_grid)` to include them (not in dry models), see [`cloud_regions`](@ref) for the assumptions this needs. When passing on `longwave` or `shortwave`
explicitly, construct them with the same `spectroscopy`."""
function SimpleSpectralRadiation(
        SG::SpectralGrid;
        spectroscopy::SimpleSpectralSpectroscopy = SimpleSpectralSpectroscopy(),
        number_of_wavenumbers_longwave::Integer = 31,
        number_of_wavenumbers_shortwave::Integer = 21,
        longwave = SimpleSpectralLongwave(SG; spectroscopy, number_of_wavenumbers = number_of_wavenumbers_longwave),
        shortwave = SimpleSpectralShortwave(SG; spectroscopy, number_of_wavenumbers = number_of_wavenumbers_shortwave),
        clouds = NoClouds(SG),
        cloud_optics = SimpleSpectralCloudOptics(SG),
        kwargs...
    )
    (; reference_pressure, continuum_temperature, continuum_sensitivity) = spectroscopy
    return SimpleSpectralRadiation{SG.NF, typeof(longwave), typeof(shortwave), typeof(clouds), typeof(cloud_optics), Base.RefValue{Int}}(;
        longwave, shortwave, clouds, cloud_optics,
        reference_pressure, continuum_temperature, continuum_sensitivity,
        continuum_vapor_pressure = bolton_vapor_pressure(continuum_temperature),
        kwargs...
    )
end

Base.show(io::IO, R::SimpleSpectralRadiation) = show(io, R, values = false)

function initialize!(radiation::SimpleSpectralRadiation, model::PrimitiveEquation)
    initialize!(radiation.longwave, model)
    initialize!(radiation.shortwave, model)
    initialize!(radiation.clouds, model)
    Δt = model.time_stepping.Δt_millisec
    radiation.update_every_n_steps[] = max(1, round(Int, Millisecond(radiation.update_interval) / Δt))
    return nothing
end

function variables(radiation::SimpleSpectralRadiation, model::AbstractModel)
    layers = GridXYZ()
    interfaces = Grid3D(n = get_nlayers(model) + 1)
    work(name, dims, desc, units = "1") = ParameterizationVariable(name, dims; desc, units, namespace = :simple_spectral)
    return (
        # standard diagnostics of longwave and shortwave radiation, and those of the clouds
        variables(radiation.longwave)...,
        variables(radiation.shortwave)...,
        variables(radiation.clouds)...,
        # radiation is only calculated every `update_interval`
        ParameterizationVariable(:hold, ScalarDim(), desc = "Use the last radiation calculation on this time step? (0/1)", units = "1", namespace = :simple_spectral),
        work(:heating, layers, "Radiative heating rate of the last calculation", "K/s"),
        # column work arrays
        work(:air, layers, "Mass of air", "kg/m^2"),
        work(:h2o, layers, "Pressure-scaled water vapor path", "kg/m^2"),
        work(:co2, layers, "Pressure-scaled CO2 path", "kg/m^2"),
        work(:continuum, layers, "Scaled water vapor path of the continuum", "kg/m^2"),
        work(:interface_temperature, interfaces, "Temperature at layer interfaces", "K"),
        work(:net_flux, interfaces, "Net downward radiative flux at layer interfaces", "W/m^2"),
        work(:transmittance, layers, "Layer transmittance"),
        work(:reflectance, layers, "Layer reflectance"),
        work(:source_up, layers, "Upward source of a layer", "W/m^2"),
        work(:source_down, layers, "Downward source of a layer", "W/m^2"),
        work(:stack_albedo, interfaces, "Albedo of everything below an interface"),
        work(:stack_source, interfaces, "Upward source of everything below an interface", "W/m^2"),
    )
end

"""$(TYPEDSIGNATURES)
Decide whether radiation is calculated on this time step, for all columns: on the first time step (and the spin-up steps
of the time integration) and then every `update_interval`."""
function parameterization!(vars::Variables, radiation::SimpleSpectralRadiation, model::PrimitiveEquation)
    (; hold) = vars.parameterizations.simple_spectral
    n = vars.prognostic.clock.time_step_counter         # 0 for spin-up steps
    hold[] = ifelse(n % radiation.update_every_n_steps[] == 0, 0, 1)
    return nothing
end

"""$(TYPEDSIGNATURES)
Longwave and shortwave radiation with the Simple Spectral Model in column `ij`. Every `update_interval` diagnose clouds, scale the
absorbers and solve for the fluxes of both streams, otherwise use the heating rates of the last calculation. The
diagnosed fluxes, e.g. at the surface, are not changed in between."""
@propagate_inbounds function parameterization!(ij, vars, radiation::SimpleSpectralRadiation, model)
    W = vars.parameterizations.simple_spectral
    dTdt = get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, radiation)

    if W.hold[] == 0
        calculate_radiation!(ij, vars, W, radiation, model)
    end

    for k in 1:size(dTdt, 2)
        dTdt[ij, k] += W.heating[ij, k]
    end
    return nothing
end

"""$(TYPEDSIGNATURES)
Calculate the radiative fluxes in column `ij` and the heating rates `W.heating` of every layer from the convergence of the net flux."""
@propagate_inbounds function calculate_radiation!(ij, vars, W, radiation::SimpleSpectralRadiation, model)
    pₛ = vars.parameterizations.surface_pressure[ij]
    nlayers = size(W.heating, 2)

    clouds = clouds!(ij, vars, radiation.clouds, model)
    regions = cloud_regions(ij, clouds, radiation.cloud_optics, pₛ, model)

    # as other schemes: cloud cover as a proxy for direct/diffuse radiation to combine black/white-sky surface albedos
    combine_albedos!(ij, vars, 1 - clouds.cloud_cover)

    absorber_paths!(ij, vars, W, radiation, model)
    interface_temperature!(ij, vars, W, radiation, model)

    for k in 1:(nlayers + 1)
        W.net_flux[ij, k] = 0
    end
    shortwave_radiative_transfer!(ij, vars, W, regions, radiation.shortwave, radiation.cloud_optics, model)
    longwave_radiative_transfer!(ij, vars, W, regions, radiation.longwave, radiation.cloud_optics, model)

    cₚ = model.atmosphere.heat_capacity
    for k in 1:nlayers
        absorbed = W.net_flux[ij, k] - W.net_flux[ij, k + 1]                # [W/m²]
        W.heating[ij, k] = flux_to_tendency(absorbed / cₚ, pₛ, k, model)
    end
    return nothing
end

"""$(TYPEDSIGNATURES)
Mass paths [kg/m²] of the absorbers in every layer of column `ij`, scaled such that optical depth is the path times the absorption
coefficient at reference conditions: lines with pressure (pressure broadening), the water vapor continuum with
vapor pressure (self broadening) and temperature. Dry models have no water vapor."""
@propagate_inbounds function absorber_paths!(ij, vars, W, radiation::SimpleSpectralRadiation, model)
    T = get_prognostic_step(vars.grid.temperature, model.time_stepping, radiation)
    NF = eltype(T)
    nlayers = size(T, 2)
    has_humidity = haskey(vars.grid, :humidity)

    (; reference_pressure, continuum_temperature, continuum_sensitivity, continuum_vapor_pressure) = radiation
    coord = model.geometry.vertical_coordinates
    pₛ = vars.parameterizations.surface_pressure[ij]
    g = model.planet.gravity
    mol_ratio = has_humidity ? model.atmosphere.mol_ratio : one(NF)         # water vapor to dry air

    co2 = co2_concentration(vars.prognostic, radiation.reference_co2)       # [ppm]
    co2_mixing_ratio = co2 * NF(1.0e-6) * NF(44) / model.atmosphere.mol_mass_dry_air    # [kg/kg]

    for k in 1:nlayers
        q = has_humidity ?
            max(get_prognostic_step(vars.grid.humidity, model.time_stepping, radiation)[ij, k], zero(NF)) :
            zero(NF)
        p = pressure(k, pₛ, coord)
        air = pressure_thickness(k, pₛ, coord) / g
        mixing_ratio = q / (1 - q)                      # python_SSM takes water per mass of dry air times mass of (moist) air
        vapor_pressure = p * mixing_ratio / (mol_ratio + mixing_ratio)

        W.air[ij, k] = air
        W.h2o[ij, k] = air * mixing_ratio * p / reference_pressure
        W.co2[ij, k] = air * co2_mixing_ratio * p / reference_pressure
        W.continuum[ij, k] = air * mixing_ratio * vapor_pressure / continuum_vapor_pressure *
            exp(continuum_sensitivity * (continuum_temperature - T[ij, k]))
    end
    return nothing
end

"""$(TYPEDSIGNATURES)
Air temperature at layer interfaces in column `ij`, linear in the logarithm of pressure between layers and extrapolated from the lowest two
layers to the surface. The top of the atmosphere has the temperature of the uppermost layer. The surface temperature is
not used for the lowermost interface: a thick lowest layer would otherwise emit towards the surface at the surface's own temperature."""
@propagate_inbounds function interface_temperature!(ij, vars, W, radiation::SimpleSpectralRadiation, model)
    T = get_prognostic_step(vars.grid.temperature, model.time_stepping, radiation)
    nlayers = size(T, 2)
    coord = model.geometry.vertical_coordinates
    pₛ = vars.parameterizations.surface_pressure[ij]

    W.interface_temperature[ij, 1] = T[ij, 1]
    W.interface_temperature[ij, nlayers + 1] = T[ij, nlayers]               # for one layer, otherwise overwritten
    for k in 2:nlayers
        p_above, p_below = pressure(k - 1, pₛ, coord), pressure(k, pₛ, coord)
        lapse_rate = (T[ij, k] - T[ij, k - 1]) / log(p_below / p_above)     # dT/dlog(p)
        W.interface_temperature[ij, k] = T[ij, k - 1] + lapse_rate * log(pressure_half(k, pₛ, coord) / p_above)
        if k == nlayers
            W.interface_temperature[ij, k + 1] = T[ij, k] + lapse_rate * log(pressure_half(k + 1, pₛ, coord) / p_below)
        end
    end
    return nothing
end
