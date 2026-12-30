export SimpleSpectralShortwave

"""Shortwave part of [`SimpleSpectralRadiation`](@ref): absorption by water vapor, Rayleigh scattering and clouds.
Two-stream solution of every layer (Meador and Weaver, 1980, with PIFM coefficients) and the adding method
(Shonk and Hogan, 2008). Holds the coefficients at every wavenumber. $(TYPEDFIELDS)"""
struct SimpleSpectralShortwave{VectorType} <: AbstractShortwaveRadiativeTransfer
    "[DERIVED] Wavenumbers [cm⁻¹]"
    wavenumber::VectorType

    "[DERIVED] Width of the wavenumber intervals [cm⁻¹]"
    wavenumber_width::VectorType

    "[DERIVED] Fraction of the incoming solar radiation in each interval [1]"
    solar_fraction::VectorType

    "[DERIVED] Absorption coefficient of water vapor [m²/kg]"
    absorption_h2o::VectorType

    "[DERIVED] Rayleigh scattering coefficient of air [m²/kg]"
    rayleigh_scattering::VectorType
end

Adapt.@adapt_structure SimpleSpectralShortwave

"""$(TYPEDSIGNATURES)
Shortwave part of [`SimpleSpectralRadiation`](@ref) evaluated at `number_of_wavenumbers`, or at the `wavenumbers`
of a [`WavenumberGrid`](@ref). `integrate_planck = false` uses the solar spectrum at the wavenumber instead
of its integral over the interval."""
function SimpleSpectralShortwave(
        SG::SpectralGrid;
        spectroscopy::SimpleSpectralSpectroscopy = SimpleSpectralSpectroscopy(),
        number_of_wavenumbers::Integer = 21,
        wavenumbers::WavenumberGrid = shortwave_wavenumbers(number_of_wavenumbers, spectroscopy),
        integrate_planck::Bool = true,
    )
    on_device(x) = on_architecture(SG.architecture, SG.NF.(x))
    ν = wavenumbers.centers
    sun = planck_flux(spectroscopy.sun_temperature, wavenumbers, integrate = integrate_planck)
    return SimpleSpectralShortwave(
        on_device(ν),
        on_device(diff(wavenumbers.edges)),
        on_device(sun / sum(sun)),
        on_device(line_absorption.(ν, Ref(spectroscopy.shortwave_h2o))),
        on_device(spectroscopy.rayleigh * rayleigh_scattering.(ν)),
    )
end

Base.show(io::IO, S::SimpleSpectralShortwave) = show(io, S, values = false)
initialize!(::SimpleSpectralShortwave, ::PrimitiveEquation) = nothing

"""$(TYPEDSIGNATURES)
Two-stream solution of a layer with uniform properties: Meador and Weaver (1980), Eqs. 14-18, 25 and 26, with PIFM
coefficients (Zdunkowski et al., 1980), rearranged to avoid overflow and rounding errors. The layer is given
by its optical depths of absorption `τ_abs` and scattering `τ_sca`, whose ratio determines the
single-scattering albedo without the rounding error of `1 - ω` in single precision, and its asymmetry factor `g`.
Returns reflectance `R` and transmittance `T` for diffuse radiation, the parts `R₀`, `T₀` of the direct beam
scattered up and down per unit flux normal to the beam, and the transmittance `t₀` of the direct beam."""
@inline function two_stream_layer(τ_abs::NF, τ_sca::NF, g::NF, μ₀::NF) where {NF}
    τ = τ_abs + τ_sca
    co_albedo = τ_abs / max(τ, floatmin(NF))
    ω = 1 - co_albedo

    γ₁ = (8 - ω * (5 + 3g)) / 4
    γ₂ = 3ω * (1 - g) / 4
    γ₃ = (2 - 3μ₀ * g) / 4
    γ₄ = 1 - γ₃
    α₁ = γ₁ * γ₄ + γ₂ * γ₃
    α₂ = γ₁ * γ₃ + γ₂ * γ₄
    λ = sqrt(max(2co_albedo * (γ₁ + γ₂), NF(1.0e-12)))      # γ₁ - γ₂ = 2(1 - ω)

    # step off the removable singularity of R₀, T₀ at λμ₀ = 1
    tolerance = sqrt(eps(NF))
    singular = abs(1 - λ * μ₀) < tolerance
    μ = ifelse(singular, μ₀ * (1 + 2tolerance), μ₀)

    d = -expm1(-τ / μ)              # 1 - t₀, expm1 is accurate for thin layers
    m₁ = -expm1(-λ * τ)             # 1 - e
    t₀ = 1 - d
    e = 1 - m₁
    e² = e^2
    m₂ = m₁ * (1 + e)               # 1 - e²

    denominator = λ * (1 + e²) + γ₁ * m₂
    R = γ₂ * m₂ / denominator
    T = 2λ * e / denominator

    c = μ * ω / (denominator * (1 - (λ * μ)^2))
    R₀ = c * ((α₂ - μ * λ^2 * γ₃) * m₂ + λ * (γ₃ - μ * α₂) * (m₁^2 + 2e * d))
    T₀ = c * (λ * (γ₄ + μ * α₁) * (d * (1 + e²) - m₁^2) - t₀ * (α₁ + μ * λ^2 * γ₄) * m₂)

    # a layer cannot scatter more than it takes from the beam
    R₀ = clamp(R₀, zero(NF), μ * d)
    T₀ = clamp(T₀, zero(NF), μ * d - R₀)

    # the direct beam itself is not singular
    t₀ = singular ? exp(-τ / μ₀) : t₀
    return R, T, R₀, T₀, t₀
end

"""$(TYPEDSIGNATURES)
Shortwave fluxes in column `ij`, integrated over all wavenumbers and `regions` (clear sky and clouds). Adds the net
downward flux at layer interfaces to `net_flux` of the work arrays `W` and stores the surface and top-of-atmosphere fluxes."""
@propagate_inbounds function shortwave_radiative_transfer!(ij, vars, W, regions, shortwave::SimpleSpectralShortwave, optics, model)
    NF = eltype(W.net_flux)
    nlayers = size(W.air, 2)

    land_fraction = model.land_sea_mask.land_fraction[ij]
    albedo_ocean = vars.parameterizations.ocean.albedo[ij]
    albedo_land = vars.parameterizations.land.albedo[ij]
    albedo::NF = (1 - land_fraction) * albedo_ocean + land_fraction * albedo_land

    μ₀::NF = vars.parameterizations.cos_zenith[ij]
    # solar constant at the current Sun–planet distance, normal to the beam [W/m²]
    S₀::NF = model.planet.solar_constant * solar_distance_factor(vars)

    surface_down = zero(NF)
    outgoing = zero(NF)

    if μ₀ > 0                                       # skip the night side
        (; solar_fraction, absorption_h2o, rayleigh_scattering) = shortwave
        (; scattering_albedo, asymmetry) = optics

        # delta-Eddington scaling of clouds (Joseph et al., 1976): forward peak is not scattered
        forward_peak = asymmetry^2
        cloud_absorption = optics.shortwave_extinction * (1 - scattering_albedo)
        cloud_scattering = optics.shortwave_extinction * scattering_albedo * (1 - forward_peak)
        cloud_asymmetry = asymmetry / (1 + asymmetry)

        for iν in eachindex(solar_fraction), region in regions
            fraction = region.fraction
            fraction > 0 || continue

            # DIRECT BEAM downward and optical properties of every layer
            S = S₀ * solar_fraction[iν]
            W.net_flux[ij, 1] += fraction * μ₀ * S
            for k in 1:nlayers
                cloud_path = cloud_water_path(k, region, W.air[ij, k])
                τ_cloud = cloud_scattering * cloud_path
                τ_sca = rayleigh_scattering[iν] * W.air[ij, k] + τ_cloud
                τ_abs = absorption_h2o[iν] * W.h2o[ij, k] + cloud_absorption * cloud_path
                g = cloud_asymmetry * τ_cloud / max(τ_sca, floatmin(NF))    # Rayleigh scattering is symmetric

                R, T, R₀, T₀, t₀ = two_stream_layer(τ_abs, τ_sca, g, μ₀)
                W.reflectance[ij, k] = R
                W.transmittance[ij, k] = T
                W.source_up[ij, k] = R₀ * S
                W.source_down[ij, k] = T₀ * S
                S *= t₀
                W.net_flux[ij, k + 1] += fraction * μ₀ * S
            end
            surface_down += fraction * μ₀ * S

            # UPWARD: albedo A of everything below an interface and the diffuse flux Q it emits, Shonk and Hogan (2008), Eqs. 8-11
            A = albedo
            Q = albedo * μ₀ * S
            W.stack_albedo[ij, nlayers + 1] = A
            W.stack_source[ij, nlayers + 1] = Q
            for k in nlayers:-1:1
                R, T = W.reflectance[ij, k], W.transmittance[ij, k]
                β = inv(1 - A * R)                  # multiple reflections between layer k and below
                Q = W.source_up[ij, k] + T * β * (Q + A * W.source_down[ij, k])
                A = R + T^2 * A * β
                W.stack_albedo[ij, k] = A
                W.stack_source[ij, k] = Q
            end
            W.net_flux[ij, 1] -= fraction * Q
            outgoing += fraction * Q

            # DIFFUSE downward, and upward from the albedo of everything below
            D = zero(NF)
            for k in 1:nlayers
                R, T = W.reflectance[ij, k], W.transmittance[ij, k]
                A, Q = W.stack_albedo[ij, k + 1], W.stack_source[ij, k + 1]
                D = (T * D + R * Q + W.source_down[ij, k]) / (1 - A * R)
                U = A * D + Q
                W.net_flux[ij, k + 1] += fraction * (D - U)
            end
            surface_down += fraction * D
        end
    end

    vars.parameterizations.ocean.surface_shortwave_up[ij] = albedo_ocean * surface_down
    vars.parameterizations.land.surface_shortwave_up[ij] = albedo_land * surface_down
    vars.parameterizations.surface_shortwave_up[ij] = albedo * surface_down
    vars.parameterizations.surface_shortwave_down[ij] = surface_down
    vars.parameterizations.outgoing_shortwave[ij] = outgoing
    vars.parameterizations.albedo[ij] = albedo
    return nothing
end
