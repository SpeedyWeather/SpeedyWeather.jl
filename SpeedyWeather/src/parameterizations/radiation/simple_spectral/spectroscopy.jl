# Spectroscopy, wavenumber grids and tables of the Simple Spectral Model (SSM). Everything here is
# evaluated once, in Float64 on the CPU, when a scheme is constructed.
# Translated from https://github.com/AndrewILWilliams/python_SSM

# Physical constants of the spectroscopy, rounded as in RTE-RRTMGP's SSM
const SSM_PLANCK = 6.62607554e-34           # Planck constant [J s]
const SSM_LIGHT_SPEED = 2.99792458e8        # [m/s]
const SSM_BOLTZMANN = 1.38065812e-23        # [J/K]
const SSM_STANDARD_GRAVITY = 9.80665        # [m/s²], with SSM_STANDARD_PRESSURE: mass of the standard atmosphere
const SSM_STANDARD_PRESSURE = 101325.0      # [Pa]

"Spectral range of the longwave and shortwave [cm⁻¹], as in RTE-RRTMGP"
const SSM_LONGWAVE_LIMITS = (0.0, 3500.0)
const SSM_SHORTWAVE_LIMITS = (0.0, 50000.0)

export SimpleSpectralSpectroscopy

"""Spectroscopic parameters of the Simple Spectral Model. Absorption lines are sums of exponentials
in wavenumber `ν`, `κ(ν) = Σᵢ kᵢ exp(-|ν - νᵢ|/lᵢ)`, each given as a tuple `(k, ν₀, l)` in
[m²/kg], [cm⁻¹], [cm⁻¹]. The water vapor continuum is constant within wavenumber ranges.
Any number of exponentials or ranges can be used. Only needed to construct a
[`SimpleSpectralRadiation`](@ref), which precomputes the coefficients at its wavenumbers.
$(TYPEDFIELDS)"""
@kwdef struct SimpleSpectralSpectroscopy
    # Lines from RTE-RRTMGP's SSM, pull request 379, commit 23cb3e2
    "[OPTION] Longwave H₂O lines: rotation band, core and wings of the vibration-rotation band"
    longwave_h2o::Vector{NTuple{3, Float64}} = [(298, 0, 64), (12, 1600, 36), (16, 1600, 54)]

    "[OPTION] Longwave CO₂ lines: 15 μm band"
    longwave_co2::Vector{NTuple{3, Float64}} = [(110, 667, 12)]

    "[OPTION] Shortwave H₂O lines: all near-infrared bands, smoothed into one slope"
    shortwave_h2o::Vector{NTuple{3, Float64}} = [(1, 0, 1200)]

    "[OPTION] Pressure at which the line coefficients apply [Pa]"
    reference_pressure::Float64 = 50000

    # Williams (2026), Eqs. 6 and 8 and Table 1
    "[OPTION] Longwave H₂O self-continuum in each wavenumber range, at `continuum_temperature` and saturation [m²/kg]"
    continuum::Vector{Float64} = [0.004, 0.0002]

    "[OPTION] Boundaries between the wavenumber ranges of the continuum [cm⁻¹]"
    continuum_edges::Vector{Float64} = [1700]

    "[OPTION] Decrease of continuum absorption with temperature [1/K]"
    continuum_sensitivity::Float64 = 0.02

    "[OPTION] Reference temperature of the continuum [K]"
    continuum_temperature::Float64 = 260

    "[OPTION] Include Rayleigh scattering in the shortwave?"
    rayleigh::Bool = true

    "[OPTION] Colour temperature of sunlight [K]"
    sun_temperature::Float64 = 5760
end

"""$(TYPEDSIGNATURES) Sum of `k*exp(-|ν - ν₀|/l)` over all `(k, ν₀, l)` in `lines` [m²/kg]."""
line_absorption(ν, lines) = sum(k * exp(-abs(ν - ν₀) / l) for (k, ν₀, l) in lines; init = 0.0)

"""$(TYPEDSIGNATURES) Water vapor continuum absorption at reference conditions [m²/kg]."""
continuum_absorption(ν, S::SimpleSpectralSpectroscopy) = S.continuum[searchsortedlast(S.continuum_edges, ν) + 1]

"""$(TYPEDSIGNATURES) Rayleigh scattering per mass of air [m²/kg], Hansen and Travis (1974), Eq. 2.30."""
function rayleigh_scattering(ν)
    x = (ν / 1.0e4)^2                       # 1/wavelength² [μm⁻²]
    optical_depth = 0.008569 * x^2 * (1 + 0.0113 * x + 0.00013 * x^2)
    return optical_depth * SSM_STANDARD_GRAVITY / SSM_STANDARD_PRESSURE
end

"""$(TYPEDSIGNATURES) Planck flux πB(T) per wavenumber ν [W/m²/cm⁻¹]."""
function planck_flux(T, ν)
    k = 100 * max(ν, 1.0e-6)                # [m⁻¹]
    (h, c, k_B) = (SSM_PLANCK, SSM_LIGHT_SPEED, SSM_BOLTZMANN)
    return 200π * h * c^2 * k^3 / expm1(h * c * k / (k_B * T))
end

"""$(TYPEDSIGNATURES) Saturation vapor pressure over liquid water [Pa], Bolton (1980). Part of the spectroscopy
(normalization of the continuum), therefore independent of the `saturation_vapor_pressure` of the model."""
bolton_vapor_pressure(T) = 611.2 * exp(17.67 * (T - 273.15) / (T - 29.65))

export WavenumberGrid

"""Wavenumbers at which a [`SimpleSpectralRadiation`](@ref) is evaluated. Fluxes are integrated over the
intervals between `edges` with absorption evaluated at the wavenumbers `centers`. $(TYPEDFIELDS)"""
struct WavenumberGrid
    "Wavenumber of each interval at which absorption is evaluated [cm⁻¹]"
    centers::Vector{Float64}

    "Edges of the intervals, one more than `centers` [cm⁻¹]"
    edges::Vector{Float64}

    function WavenumberGrid(centers, edges)
        length(edges) == length(centers) + 1 ||
            throw(DimensionMismatch("$(length(centers)) wavenumbers need $(length(centers) + 1) edges, got $(length(edges))"))
        issorted(edges, lt = <=) || throw(ArgumentError("Edges of a WavenumberGrid have to increase"))
        return new(centers, edges)
    end
end

"""$(TYPEDSIGNATURES) `WavenumberGrid` from `edges`, with wavenumbers in the centre of each interval."""
WavenumberGrid(edges::AbstractVector) = WavenumberGrid((edges[1:(end - 1)] + edges[2:end]) / 2, edges)

Base.length(grid::WavenumberGrid) = length(grid.centers)
Base.show(io::IO, grid::WavenumberGrid) =
    print(io, "WavenumberGrid with $(length(grid)) intervals, $(first(grid.edges)) to $(last(grid.edges)) cm⁻¹")

"""$(TYPEDSIGNATURES) `n` intervals of equal width between `limits` [cm⁻¹]."""
uniform_wavenumbers(n::Integer, limits) = WavenumberGrid(collect(range(limits..., n + 1)))

"""$(TYPEDSIGNATURES)
`n` intervals between `limits` [cm⁻¹] with a width inversely proportional to the spectral slope of the
`optical_depth(ν)` of a reference column, `Δν ~ 1/|∂log(τ)/∂ν|`, so that `log(τ)` changes by the same amount
across every interval: high resolution on the flanks of absorption bands, low resolution in the window."""
function optical_depth_wavenumbers(n::Integer, limits, optical_depth; nfine::Integer = 100_001)
    ν = range(limits..., nfine)[2:end]      # Rayleigh scattering vanishes at ν = 0
    log_τ = log.(optical_depth.(ν))
    all(isfinite, log_τ) || throw(ArgumentError("The optical depth of the reference column has to be positive at all wavenumbers"))
    accumulated = pushfirst!(cumsum(abs.(diff(log_τ))), 0.0)

    edges = map(range(0, accumulated[end], n + 1)) do a
        i = clamp(searchsortedlast(accumulated, a), 1, length(ν) - 1)
        Δ = accumulated[i + 1] - accumulated[i]
        weight = Δ > 0 ? (a - accumulated[i]) / Δ : 0.0
        ν[i] + weight * (ν[i + 1] - ν[i])
    end
    edges[1], edges[end] = limits
    return WavenumberGrid(edges)
end

"""$(TYPEDSIGNATURES) Planck flux at temperature `T` in every interval of `grid` [W/m²], integrated over the
interval with Gauss-Legendre quadrature, or with `integrate = false` its value at the wavenumber times the width."""
function planck_flux(T, grid::WavenumberGrid; integrate::Bool = true, n::Integer = 16)
    (; centers, edges) = grid
    integrate || return planck_flux.(T, centers) .* diff(edges)
    x, w = FastGaussQuadrature.gausslegendre(n)
    return map(eachindex(centers)) do i
        middle, half = (edges[i] + edges[i + 1]) / 2, (edges[i + 1] - edges[i]) / 2
        half * sum(w[j] * planck_flux(T, middle + half * x[j]) for j in 1:n)
    end
end

"""$(TYPEDSIGNATURES)
Absorber paths [kg/m²] of a reference column, used for the default wavenumber grid only: a pseudoadiabat from
`surface_temperature` up to an isothermal stratosphere, at fixed relative humidity and with constant humidity
in the stratosphere."""
function reference_column_paths(
        S::SimpleSpectralSpectroscopy;
        surface_temperature = 290.0,
        relative_humidity = 0.7,
        co2 = 280.0e-6,
        stratosphere_temperature = 200.0,
        surface_pressure = 1.0e5,
        top_pressure = 100.0,
        nlayers = 60,
    )
    cₚ, R, L, g = 1004.64, 287.0, 2.5e6, SSM_STANDARD_GRAVITY
    ε, ε_co2 = 0.018 / 0.029, 0.044 / 0.029         # molar mass relative to dry air, rounded as in RTE-RRTMGP's SSM

    function lapse_rate(T, logp)                    # pseudoadiabatic dT/dlog(p)
        eₛ = bolton_vapor_pressure(T)
        w = ε * eₛ / max(exp(logp) - eₛ, 1.0)
        return R * T / cₚ * (1 + L * w / (R * T)) / (1 + L^2 * w * ε / (cₚ * R * T^2))
    end

    # midpoint steps upward from the surface
    logp = range(log(surface_pressure), log(top_pressure), 2001)
    h = step(logp)
    T_profile = fill(float(stratosphere_temperature), length(logp))
    T_profile[1] = surface_temperature
    for i in 1:(length(logp) - 1)
        T_middle = T_profile[i] + h / 2 * lapse_rate(T_profile[i], logp[i])
        T_profile[i + 1] = max(T_profile[i] + h * lapse_rate(T_middle, logp[i] + h / 2), stratosphere_temperature)
    end
    function temperature(p)
        x = (log(p) - logp[1]) / h
        i = clamp(floor(Int, x), 0, length(logp) - 2)
        return T_profile[i + 1] + (x - i) * (T_profile[i + 2] - T_profile[i + 1])
    end

    p_half = surface_pressure * range((top_pressure / surface_pressure)^0.4, 1, nlayers + 1) .^ 2.5
    p = sqrt.(p_half[2:end] .* p_half[1:(end - 1)])
    T = temperature.(p)
    e = relative_humidity * bolton_vapor_pressure.(T)
    h2o = e ./ (p - e)                              # mole fraction relative to dry air
    tropopause = findfirst(>(stratosphere_temperature + 1.0e-6), T)
    isnothing(tropopause) || (h2o[1:(tropopause - 1)] .= h2o[tropopause])

    air = diff(p_half) / g
    m_h2o = air .* h2o * ε
    vapor_pressure = p .* h2o ./ (1 .+ h2o)
    warm = exp.(S.continuum_sensitivity * (S.continuum_temperature .- T))
    return (;
        air = sum(air),
        h2o = sum(m_h2o .* p) / S.reference_pressure,
        co2 = sum(air .* p) * co2 * ε_co2 / S.reference_pressure,
        continuum = sum(m_h2o .* vapor_pressure .* warm) / bolton_vapor_pressure(S.continuum_temperature),
    )
end

"""$(TYPEDSIGNATURES)
Default longwave `WavenumberGrid` with `n` intervals, see [`optical_depth_wavenumbers`](@ref). Keyword arguments are
passed on to the reference column, e.g. `surface_temperature` or `co2` (mole fraction)."""
function longwave_wavenumbers(n::Integer, S::SimpleSpectralSpectroscopy = SimpleSpectralSpectroscopy(); kwargs...)
    u = reference_column_paths(S; kwargs...)
    return optical_depth_wavenumbers(
        n, SSM_LONGWAVE_LIMITS, ν ->
        u.h2o * line_absorption(ν, S.longwave_h2o) + u.co2 * line_absorption(ν, S.longwave_co2) +
            u.continuum * continuum_absorption(ν, S)
    )
end

"""$(TYPEDSIGNATURES)
Default shortwave `WavenumberGrid` with `n` intervals, see [`longwave_wavenumbers`](@ref)."""
function shortwave_wavenumbers(n::Integer, S::SimpleSpectralSpectroscopy = SimpleSpectralSpectroscopy(); kwargs...)
    u = reference_column_paths(S; kwargs...)
    return optical_depth_wavenumbers(
        n, SSM_SHORTWAVE_LIMITS, ν ->
        u.h2o * line_absorption(ν, S.shortwave_h2o) + S.rayleigh * u.air * rayleigh_scattering(ν)
    )
end
