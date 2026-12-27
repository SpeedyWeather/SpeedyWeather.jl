export SimpleSpectralLongwave

"""Longwave part of [`SimpleSpectralRadiation`](@ref): absorption and emission by water vapor (lines and
continuum), CO₂ and clouds without scattering, along one angle and with a source that is linear in optical depth
within each layer. Holds the absorption coefficients and a table of the Planck flux at every wavenumber.
$(TYPEDFIELDS)"""
@parameterized @kwdef struct SimpleSpectralLongwave{NF, VectorType, MatrixType} <: AbstractLongwaveRadiativeTransfer
    "[OPTION] Emissivity of the ocean surface [1]"
    @param emissivity_ocean::NF = 0.98 (bounds = 0 .. 1,)

    "[OPTION] Emissivity of the land surface [1]"
    @param emissivity_land::NF = 0.98 (bounds = 0 .. 1,)

    "[OPTION] Diffusivity factor, secant of the single angle [1]"
    @param diffusivity::NF = 1 / 0.6096748751 (bounds = Positive,)

    "[DERIVED] Wavenumbers [cm⁻¹]"
    wavenumber::VectorType

    "[DERIVED] Width of the wavenumber intervals [cm⁻¹]"
    wavenumber_width::VectorType

    "[DERIVED] Absorption coefficient of water vapor lines [m²/kg]"
    absorption_h2o::VectorType

    "[DERIVED] Absorption coefficient of CO₂ lines [m²/kg]"
    absorption_co2::VectorType

    "[DERIVED] Absorption coefficient of the water vapor continuum [m²/kg]"
    absorption_continuum::VectorType

    "[DERIVED] Planck flux [W/m²] per wavenumber interval (1st dimension) and temperature (2nd dimension)"
    planck_table::MatrixType

    "[OPTION] Lowest temperature in the Planck table [K], colder temperatures emit as this one"
    table_temperature_min::NF = 100

    "[OPTION] Temperature step of the Planck table [K]"
    table_temperature_step::NF = 0.5
end

Adapt.@adapt_structure SimpleSpectralLongwave

"""$(TYPEDSIGNATURES)
Longwave part of [`SimpleSpectralRadiation`](@ref) evaluated at `number_of_wavenumbers`, or at the `wavenumbers`
of a [`WavenumberGrid`](@ref). `integrate_planck = false` uses the Planck function at the
wavenumber instead of its integral over the interval. Other keyword arguments are fields of `SimpleSpectralLongwave`."""
function SimpleSpectralLongwave(
        SG::SpectralGrid;
        spectroscopy::SimpleSpectralSpectroscopy = SimpleSpectralSpectroscopy(),
        number_of_wavenumbers::Integer = 41,
        wavenumbers::WavenumberGrid = longwave_wavenumbers(number_of_wavenumbers, spectroscopy),
        integrate_planck::Bool = true,
        table_temperature_min = 100,
        table_temperature_max = 400,
        table_temperature_step = 0.5,
        kwargs...
    )
    on_device(x) = on_architecture(SG.architecture, SG.NF.(x))
    ν = wavenumbers.centers
    temperatures = table_temperature_min:table_temperature_step:table_temperature_max
    planck_table = stack(planck_flux(T, wavenumbers, integrate = integrate_planck) for T in temperatures)

    wavenumber = on_device(ν)
    planck_table = on_device(planck_table)
    return SimpleSpectralLongwave{SG.NF, typeof(wavenumber), typeof(planck_table)}(;
        wavenumber,
        wavenumber_width = on_device(diff(wavenumbers.edges)),
        absorption_h2o = on_device(line_absorption.(ν, Ref(spectroscopy.longwave_h2o))),
        absorption_co2 = on_device(line_absorption.(ν, Ref(spectroscopy.longwave_co2))),
        absorption_continuum = on_device(continuum_absorption.(ν, Ref(spectroscopy))),
        planck_table,
        table_temperature_min,
        table_temperature_step,
        kwargs...
    )
end

Base.show(io::IO, L::SimpleSpectralLongwave) = show(io, L, values = false)
initialize!(::SimpleSpectralLongwave, ::PrimitiveEquation) = nothing

"""$(TYPEDSIGNATURES)
Planck flux [W/m²] at temperature `T` in the wavenumber interval `iν`, linearly interpolated in the table.
Temperatures outside of the table are clamped to its range."""
@propagate_inbounds function planck_flux(iν::Integer, T, longwave::SimpleSpectralLongwave)
    (; planck_table) = longwave
    n = size(planck_table, 2)
    x = clamp((T - longwave.table_temperature_min) / longwave.table_temperature_step, 0, n - 1)
    # clamp the index again: a NaN temperature must not index out of bounds, it stays NaN through the weight
    i = clamp(unsafe_trunc(Int, x), 0, n - 2)
    B = planck_table[iν, i + 1]
    return B + (x - i) * (planck_table[iν, i + 2] - B)
end

"""$(TYPEDSIGNATURES)
Absorptivity `1 - t`, transmissivity `t` and weight `φ = 2((1-t)/x - t)` of the layer-mean Planck flux for a layer of
optical depth `x` along the slanted path, exact for a source that is linear in optical depth."""
@inline function longwave_layer(x::NF) where {NF}
    absorptivity = -expm1(-x)
    transmissivity = 1 - absorptivity
    thin = x < NF(0.01)                                     # series for thin layers to avoid rounding errors
    φ_thin = 2x * (NF(1 // 2) - x * (NF(1 // 3) - x / 8))
    φ = 2 * (absorptivity / ifelse(thin, one(x), x) - transmissivity)
    return absorptivity, transmissivity, ifelse(thin, φ_thin, φ)
end

"""$(TYPEDSIGNATURES)
Longwave fluxes in column `ij`, integrated over all wavenumbers and `regions` (clear sky and clouds). Adds the net
downward flux at layer interfaces to `net_flux` of the work arrays `W` and stores the surface and top-of-atmosphere fluxes."""
@propagate_inbounds function longwave_radiative_transfer!(ij, vars, W, regions, longwave::SimpleSpectralLongwave, optics, model)
    T = get_prognostic_step(vars.grid.temperature, model.time_stepping, longwave)
    sst = get_prognostic_step(vars.prognostic.ocean.sea_surface_temperature, time_stepper(model.time_stepping, :ocean), longwave)[ij]
    lst = get_prognostic_step(vars.prognostic.land.soil_temperature, time_stepper(model.time_stepping, :land), longwave)[ij, 1]
    land_fraction = model.land_sea_mask.land_fraction[ij]
    nlayers = size(T, 2)
    NF = eltype(W.net_flux)

    (; diffusivity, emissivity_ocean, emissivity_land) = longwave
    (; absorption_h2o, absorption_co2, absorption_continuum) = longwave
    emissivity = (1 - land_fraction) * emissivity_ocean + land_fraction * emissivity_land

    emission_ocean = zero(NF)           # broadband fluxes [W/m²]
    emission_land = zero(NF)
    surface_down = zero(NF)
    outgoing = zero(NF)

    for iν in eachindex(absorption_h2o)
        k_h2o, k_co2, k_continuum = absorption_h2o[iν], absorption_co2[iν], absorption_continuum[iν]
        E_ocean = emissivity_ocean * planck_flux(iν, sst, longwave)
        E_land = emissivity_land * planck_flux(iν, lst, longwave)
        E = (1 - land_fraction) * E_ocean + land_fraction * E_land
        emission_ocean += E_ocean
        emission_land += E_land

        for region in regions
            fraction = region.fraction
            fraction > 0 || continue

            # DOWNWARD, no longwave radiation from space
            D = zero(NF)
            B_top = planck_flux(iν, W.interface_temperature[ij, 1], longwave)
            for k in 1:nlayers
                τ = k_h2o * W.h2o[ij, k] + k_co2 * W.co2[ij, k] + k_continuum * W.continuum[ij, k] +
                    optics.longwave_absorption * cloud_water_path(k, region, W.air[ij, k])
                a, t, φ = longwave_layer(diffusivity * τ)

                B = planck_flux(iν, T[ij, k], longwave)
                B_bottom = planck_flux(iν, W.interface_temperature[ij, k + 1], longwave)
                D = D * t + a * B_bottom + φ * (B - B_bottom)
                W.net_flux[ij, k + 1] += fraction * D

                W.transmittance[ij, k] = t          # for the upward sweep
                W.source_up[ij, k] = a * B_top + φ * (B - B_top)
                B_top = B_bottom
            end
            surface_down += fraction * D

            # UPWARD, from surface emission and reflection
            U = E + (1 - emissivity) * D
            W.net_flux[ij, nlayers + 1] -= fraction * U
            for k in nlayers:-1:1
                U = U * W.transmittance[ij, k] + W.source_up[ij, k]
                W.net_flux[ij, k] -= fraction * U
            end
            outgoing += fraction * U
        end
    end

    U_ocean = emission_ocean + (1 - emissivity_ocean) * surface_down
    U_land = emission_land + (1 - emissivity_land) * surface_down
    vars.parameterizations.ocean.surface_longwave_up[ij] = U_ocean
    vars.parameterizations.land.surface_longwave_up[ij] = U_land
    vars.parameterizations.surface_longwave_up[ij] = (1 - land_fraction) * U_ocean + land_fraction * U_land
    vars.parameterizations.surface_longwave_down[ij] = surface_down
    vars.parameterizations.outgoing_longwave[ij] = outgoing
    return nothing
end
