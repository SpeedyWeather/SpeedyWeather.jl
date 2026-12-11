abstract type AbstractSolarDeclination <: AbstractModelComponent end
abstract type AbstractSolarTimeCorrection <: AbstractModelComponent end
abstract type AbstractZenith <: AbstractModelComponent end

# set these as constants as hour/year angle need them but
# they should not be seen as variable as we
const LENGTH_OF_DAY = Second(EARTH_DAY).value
const LENGTH_OF_YEAR = Second(EARTH_YEAR).value

"""$(TYPEDSIGNATURES)
Phase [radians] of the vernal `equinox` in the year angle, relative to the mean year (365.25 days)
not the actual year length as in `year_angle`, so that the year of `equinox` is (up to the one
day that a Feb-29 shifts `dayofyear` by in leap years) irrelevant, as documented for
`planet.equinox`. Shared by `SinSolarDeclination` and `KeplerOrbit`."""
equinox_angle(::Type{T}, equinox::Dates.AbstractDateTime) where {T} =
    convert(T, 2π * (Dates.dayofyear(equinox) - 1) * LENGTH_OF_DAY / LENGTH_OF_YEAR)

"""Coefficients to calculate the solar declination angle δ [radians] based on a simple
sine function, with Earth's axial tilt as amplitude, equinox as phase shift.
$(TYPEDFIELDS)"""
@kwdef struct SinSolarDeclination{NF, DT} <: AbstractSolarDeclination
    axial_tilt::NF = AXIAL_TILT
    equinox::DT = EARTH_EQUINOX
end

SinSolarDeclination(SG::SpectralGrid; kwargs...) = SinSolarDeclination{SG.NF}(; kwargs...)
SinSolarDeclination(P::AbstractPlanet) = SinSolarDeclination(P.axial_tilt, P.equinox)

"""
$(TYPEDSIGNATURES)
SinSolarDeclination functor, computing the solar declination angle of
angular fraction of year g [radians] using the coefficients of the
SinSolarDeclination struct. Uses LENGTH_OF_DAY and LENGTH_OF_YEAR as
Earth's constants and not from planet as Dates functionality here
is relative to the Earth calendar. The year angle `g` should reflect
slower/faster seasons."""
function (S::SinSolarDeclination)(g::NF) where {NF}
    axial_tilt = deg2rad(S.axial_tilt)
    return axial_tilt * sin(g - equinox_angle(NF, S.equinox))
end

"""Coefficients to calculate the solar declination angle δ from

    δ = 0.006918 - 0.399912*cos(g)  + 0.070257*sin(g)
                 - 0.006758*cos(2g) + 0.000907*sin(2g)
                 - 0.002697*cos(3g) + 0.001480*sin(3g)

with g the angular fraction of the year in radians. Following Spencer 1971,
Fourier series representation of the position of the sun. Search 2(5):172.

Note that this Declination type does not support an axial tilt different
from Earth's 23.4 degree. Use SinSolarDeclination instead.
$(TYPEDFIELDS)"""
@kwdef struct SolarDeclination{NF} <: AbstractSolarDeclination
    a::NF = 0.006918      # the offset +
    s1::NF = 0.070257     # s1*sin(g) +
    c1::NF = -0.399912    # c1*cos(g) +
    s2::NF = 0.000907     # s2*sin(2g) +
    c2::NF = -0.006758    # c2*cos(2g) +
    s3::NF = 0.00148      # s3*sin(3g) +
    c3::NF = -0.002697    # c3*cos(3g)
end

"""Generator function pulling the number format NF from a SpectralGrid."""
SolarDeclination(SG::SpectralGrid; kwargs...) = SolarDeclination{SG.NF}(; kwargs...)
SolarDeclination(P::AbstractPlanet; kwargs...) = SolarDeclination{typeof(P.axial_tilt)}(; kwargs...)

"""
$(TYPEDSIGNATURES)
SolarDeclination functor, computing the solar declination angle of
angular fraction of year g [radians] using the coefficients of the
SolarDeclination struct."""
function (SD::SolarDeclination)(g)
    (; a, s1, s2, s3, c1, c2, c3) = SD
    sin1g, cos1g = sincos(g)
    sin2g, cos2g = sincos(2g)
    sin3g, cos3g = sincos(3g)
    return a + s1 * sin1g + c1 * cos1g + s2 * sin2g + c2 * cos2g + s3 * sin3g + c3 * cos3g
end

"""Coefficients for the solar time correction (also called
Equation of time) which adjusts the solar hour to an oscillation
of sunrise/set by about +-16min throughout the year."""
@kwdef struct SolarTimeCorrection{NF <: AbstractFloat} <: AbstractSolarTimeCorrection
    a::NF = 0.004297      # the offset +
    s1::NF = -1.837877    # s1*sin(g) +
    c1::NF = 0.107029     # c1*cos(g) +
    s2::NF = -2.340475    # s2*sin(2g) +
    c2::NF = -0.837378    # c2*cos(2g)
end

Adapt.@adapt_structure SolarTimeCorrection
SolarTimeCorrection(SG::SpectralGrid; kwargs...) = SolarTimeCorrection{SG.NF}(; kwargs...)

"""
$(TYPEDSIGNATURES)
Functor that returns the time correction for a angular
fraction of the year g [radians], so that g=0 for Jan-01 and g=2π for Dec-31."""
function (STC::SolarTimeCorrection)(g)
    (; a, s1, s2, c1, c2) = STC
    sin1g, cos1g = sincos(g)
    sin2g, cos2g = sincos(2g)
    return deg2rad(a + s1 * sin1g + c1 * cos1g + s2 * sin2g + c2 * cos2g)
end

struct NoTimeCorrection <: AbstractSolarTimeCorrection end
Adapt.@adapt_structure NoTimeCorrection
NoTimeCorrection(::SpectralGrid; kwargs...) = NoTimeCorrection()
(STC::NoTimeCorrection)(g) = zero(g)

"""$(TYPEDSIGNATURES)
Chooses from SolarZenith (daily and seasonal cycle) or SolarZenithSeason
given the parameters in model.planet. In both cases the seasonal cycle can
be disabled, calculating the solar declination from the initial time
instead of current (orbit) time."""
function WhichZenith(
        SG::SpectralGrid,
        planet::AbstractPlanet;
        solar_declination = SinSolarDeclination(planet),
        time_correction = SolarTimeCorrection(SG),
    )
    Z = planet.daily_cycle ? SolarZenith : SolarZenithSeason
    return Z(SG; planet.seasonal_cycle, solar_declination, time_correction)
end

# function barrier, the orbit (`planet.orbit`, which defines the variables it needs) is computed
# here once per time step outside any kernel: the solar declination is passed on to the zenith
# kernels, a `KeplerOrbit` also writes the distance factor (a/r)² for the shortwave radiation
function parameterization!(vars::Variables, zenith::AbstractZenith, model::PrimitiveEquation)
    (; rotation_time, orbit_time) = vars.prognostic.clock
    (; geometry, planet) = model
    (; cos_zenith) = vars.parameterizations
    declination = orbit_position!(vars, eltype(cos_zenith), planet.orbit, zenith, planet, orbit_time)
    cos_zenith!(cos_zenith, zenith, rotation_time, orbit_time, geometry, declination)
    return nothing
end

"""$(TYPEDSIGNATURES)
Compute the orbit position at `orbit_time` and return the solar declination δ [radians]. A
`KeplerOrbit` also writes the distance factor (a/r)² into `vars.parameterizations.solar_distance_factor`,
a `CircularOrbit` writes nothing as the factor is 1 (see `solar_distance_factor`)."""
orbit_position!(vars::Variables, ::Type{T}, orbit::CircularOrbit, S::AbstractZenith, planet::AbstractPlanet, orbit_time::Dates.AbstractDateTime) where {T} =
    first(orbit_position(T, orbit, S, planet, orbit_time))

function orbit_position!(vars::Variables, ::Type{T}, orbit::KeplerOrbit, S::AbstractZenith, planet::AbstractPlanet, orbit_time::Dates.AbstractDateTime) where {T}
    declination, distance_factor = orbit_position(T, orbit, S, planet, orbit_time)
    vars.parameterizations.solar_distance_factor[] = distance_factor
    return declination
end

"""$(TYPEDSIGNATURES)
Sun-planet distance factor (a/r)² by which the solar constant is multiplied in the shortwave
radiation: read from `vars.parameterizations.solar_distance_factor` if the orbit (`KeplerOrbit`)
requires it, 1 otherwise. Decided at compile time, as `haskey` on a NamedTuple is resolved by the
compiler, so for a `CircularOrbit` nothing is read and the multiplication drops out."""
@inline solar_distance_factor(vars::Variables) =
    haskey(vars.parameterizations, :solar_distance_factor) ? vars.parameterizations.solar_distance_factor[] :
    one(eltype(vars.parameterizations.cos_zenith))

"""$(TYPEDSIGNATURES)
Solar declination δ [radians] and distance factor (a/r)² for a `CircularOrbit`: the declination
from the solar zenith's `solar_declination` component, the distance factor is 1."""
orbit_position(::Type{T}, ::CircularOrbit, S::AbstractZenith, planet::AbstractPlanet, orbit_time::Dates.AbstractDateTime) where {T} =
    (solar_declination(T, S, orbit_time), one(T))

"""$(TYPEDSIGNATURES)
Eccentric anomaly E [radians] solving Kepler's equation E - e sin(E) = M for the mean anomaly `M`
and eccentricity `e` with a fixed number of Newton iterations (no data-dependent control flow).
Converges quadratically from the starting guess E = M + e sin(M), to round-off for e ≲ 0.8."""
function eccentric_anomaly(M, e; iterations::Int = 5)
    E = M + e * sin(M)
    for _ in 1:iterations
        E -= (E - e * sin(E) - M) / (1 - e * cos(E))
    end
    return E
end

"""$(TYPEDSIGNATURES)
Solar declination δ [radians] and distance factor (a/r)² for a `KeplerOrbit` at `orbit_time`.
The year angle of `orbit_time` advances the mean anomaly, anchored so that the true solar
longitude λ is 0 at the planet's vernal `equinox`. With the eccentric anomaly E from Kepler's
equation, the true anomaly ν, λ = ν + ϖ (ϖ the longitude of perihelion),
sin(δ) = sin(tilt)·sin(λ) and (a/r)² = 1/(1 - e cos(E))²."""
function orbit_position(
        ::Type{T},
        orbit::KeplerOrbit,
        S::AbstractZenith,
        planet::AbstractPlanet,
        orbit_time::Dates.AbstractDateTime,
    ) where {T}
    e = convert(T, orbit.eccentricity)
    ϖ = deg2rad(convert(T, orbit.longitude_of_perihelion))
    tilt = deg2rad(convert(T, planet.axial_tilt))

    # mean anomaly advances uniformly with the year angle from its value at the vernal equinox
    g = year_angle(T, S, orbit_time)
    M = convert(T, orbit.mean_anomaly_equinox) + g - equinox_angle(T, planet.equinox)

    E = eccentric_anomaly(M, e)
    ν = 2 * atan(sqrt(1 + e) * sin(E / 2), sqrt(1 - e) * cos(E / 2))    # true anomaly
    λ = ν + ϖ                                                           # true solar longitude
    declination = asin(sin(tilt) * sin(λ))
    distance_factor = 1 / (1 - e * cos(E))^2                            # (a/r)²
    return declination, distance_factor
end

# as a global parameterization define the column parameterization as doing nothing
parameterization!(ij, vars::Variables, zenith::AbstractZenith, model) = nothing

export SolarZenith

"""Solar zenith angle varying with daily and seasonal cycle.
$(TYPEDFIELDS)"""
@kwdef struct SolarZenith{SD, STC, RV} <: AbstractZenith
    "[OPTION] Seasonal cycle? Otherwise daily cycle only."
    seasonal_cycle::Bool = true

    "[OPTION] Calculate seasonal cycle from this solar declination function."
    solar_declination::SD

    "[DERIVED] Use this time, set via `initialize!(model, time=...), to hold seasonal cycle fixed."
    initial_time::RV = Ref(DEFAULT_DATE)

    "[OPTION] Time correction for seasonal wobble of sunset/sunrise times"
    time_correction::STC
end

Adapt.@adapt_structure SolarZenith
SolarZenith(SG::SpectralGrid; kwargs...) =
    SolarZenith(; solar_declination = SolarDeclination(SG), time_correction = SolarTimeCorrection(SG), kwargs...)
Base.show(io::IO, Z::AbstractZenith) = show(io, Z, values = false)

function variables(::AbstractZenith)
    return (
        ParameterizationVariable(:cos_zenith, Grid2D(), desc = "Cosine of solar zenith angle", units = "1"),
    )
end

function initialize!(
        S::AbstractZenith,
        initial_time::DateTime,
        model::AbstractModel
    )
    hasproperty(model, :planet) && warn_ignored_declination(model.planet.orbit, S.solar_declination)
    return S.initial_time[] = initial_time     # to fix the season if no seasonal cycle
end

# a KeplerOrbit computes the solar declination itself, so a solar_declination other than the
# default (SinSolarDeclination, also used by CircularOrbit) would be silently ignored
warn_ignored_declination(::AbstractOrbit, solar_declination) = nothing
warn_ignored_declination(::KeplerOrbit, ::SinSolarDeclination) = nothing
warn_ignored_declination(::KeplerOrbit, solar_declination) =
    @warn "planet.orbit is a KeplerOrbit, which computes the solar declination itself: " *
    "the solar zenith's $(nameof(typeof(solar_declination))) is ignored."

"""$(TYPEDSIGNATURES)
Fraction of year as angle in radians, sawtooth from 0 at Jan-01T00:00 to 2π at the end
of Dec-31, continuous across the New Year. The length of the year is the actual length of
`time`'s year (365 or 366 days) so that no discontinuity arises for leap years.
Always calculated relative to the Earth calendar, so LENGTH_OF_DAY is used as a constant.
This is because `Dates` functions assume an Earth calendar.
Length of the seasonal cycle is instead controlled via a faster orbit time,
see `Earth`."""
function year_angle(::Type{T}, time::Dates.AbstractDateTime) where {T}
    seconds_of_year = (Dates.dayofyear(time) - 1) * LENGTH_OF_DAY + secondofday(time)
    seconds_in_year = Dates.daysinyear(time) * LENGTH_OF_DAY
    return T(2π) * T(seconds_of_year / seconds_in_year)
end

"""$(TYPEDSIGNATURES)
Angle of year [radians] of `orbit_time` for the solar zenith `S`, or of its initial time
if the seasonal cycle is disabled, see `year_angle`."""
year_angle(::Type{T}, S::AbstractZenith, orbit_time::Dates.AbstractDateTime) where {T} =
    year_angle(T, ifelse(S.seasonal_cycle, orbit_time, S.initial_time[]))

"""$(TYPEDSIGNATURES)
Solar declination angle δ [radians] at `orbit_time` for the solar zenith `S`, following its
`solar_declination` and seasonal cycle settings. Can be used to synchronize other seasonal
cycles with the solar zenith angle."""
solar_declination(::Type{T}, S::AbstractZenith, orbit_time::Dates.AbstractDateTime) where {T} =
    S.solar_declination(year_angle(T, S, orbit_time))

"""$(TYPEDSIGNATURES)
Solar declination angle δ [radians] at `orbit_time` following the `planet`'s orbit,
from `S.solar_declination` for a `CircularOrbit`, from the orbit for a `KeplerOrbit`."""
solar_declination(::Type{T}, S::AbstractZenith, orbit_time::Dates.AbstractDateTime, planet::AbstractPlanet) where {T} =
    orbit_position(T, planet.orbit, S, planet, orbit_time)[1]

"""$(TYPEDSIGNATURES)
Fraction of day in `time` as angle in radians [-π...π], noon to noon, at longitude `λ`.
Always calculated relative to the Earth calendar, so LENGTH_OF_DAY is used as constant.
This is because `Dates` functions assume an Earth date. Length of the daily cycle is instead
controlled via a faster rotation time, see `Earth`."""
function solar_hour_angle(::Type{T}, time::Dates.AbstractDateTime, λ = 0) where {T}
    day2rad = T(2π) / LENGTH_OF_DAY
    noon_in_sec = LENGTH_OF_DAY ÷ 2
    return (secondofday(time) - noon_in_sec) * day2rad + convert(T, λ)
end

"""
$(TYPEDSIGNATURES)
Calculate cos of solar zenith angle with a daily cycle
at rotation_time `rotation_time` and orbit_time `orbit_time`.
Seasonal cycle or time correction may be disabled,
depending on parameters in SolarZenith. The solar `declination` [radians]
defaults to the one from `S.solar_declination` (a circular orbit), see `orbit_position`."""
function cos_zenith!(
        cos_zenith::AbstractField{NF},
        S::SolarZenith,
        rotation_time::Dates.AbstractDateTime,
        orbit_time::Dates.AbstractDateTime,
        geometry::AbstractGeometry,
        declination = solar_declination(NF, S, orbit_time),
    ) where {NF}

    (; sinlat, coslat, lons) = geometry
    @boundscheck geometry.spectral_grid.grid == cos_zenith.grid ||
        throw(DimensionMismatch(geometry.spectral_grid.grid, cos_zenith.grid))

    # g: angular fraction of year [0...2π] for Jan-01 to Dec-31
    g = year_angle(NF, S, orbit_time)

    # time correction [radians] due to the equation of time (sunrise/set oscillation)
    tc = S.time_correction(g)

    # solar hour angle at 0˚E (longitude offset added later)
    λ = 0
    solar_hour_angle_0E = solar_hour_angle(NF, rotation_time, λ) + tc

    # solar declination angle [radians] changing from tropic of cancer to capricorn
    # throughout the year, from the orbit
    δ = convert(NF, declination)
    sinδ, cosδ = sincos(δ)

    # Launch kernel for solar zenith calculation
    launch!(
        architecture(cos_zenith), LinearWorkOrder, size(cos_zenith), solar_zenith_kernel!,
        cos_zenith, solar_hour_angle_0E, sinδ, cosδ, sinlat, coslat, lons, cos_zenith.grid.whichring
    )
    return nothing
end

# Kernel for solar zenith calculation with daily cycle
@kernel inbounds = true function solar_zenith_kernel!(
        cos_zenith,
        solar_hour_angle_0E, sinδ, cosδ, sinlat, coslat, lons, whichring
    )

    ij = @index(Global, Linear)
    j = whichring[ij]

    sinδsinϕ = sinδ * sinlat[j]
    cosδcosϕ = cosδ * coslat[j]
    h = solar_hour_angle_0E + lons[ij]      # solar hour angle at longitude λ in radians
    cos_zenith[ij] = max(0, sinδsinϕ + cosδcosϕ * cos(h))
end

export SolarZenithSeason

"""Solar zenith angle varying with seasonal cycle only.
$(TYPEDFIELDS)"""
@kwdef struct SolarZenithSeason{SD, RV} <: AbstractZenith
    "[OPTION] Seasonal cycle? Otherwise daily cycle only."
    seasonal_cycle::Bool = true

    "[OPTION] Calculate seasonal cycle from this solar declination function."
    solar_declination::SD

    "[DERIVED] Use this time, set via `initialize!(model, time=...), to hold seasonal cycle fixed."
    initial_time::RV = Ref(DEFAULT_DATE)
end

# constructor, add unused `time_correction` kwarg to mirror constructor for SolarZenith
SolarZenithSeason(SG::SpectralGrid; solar_declination = SolarDeclination(SG), time_correction = nothing, kwargs...) =
    SolarZenithSeason(; solar_declination, kwargs...)

Adapt.@adapt_structure SolarZenithSeason

"""
$(TYPEDSIGNATURES)
Calculate cos of solar zenith angle as daily average
at rotation_time `rotation_time` and orbit_time `orbit_time`.
Seasonal cycle or time correction may be disabled,
depending on parameters in SolarZenithSeason. The solar `declination` [radians]
defaults to the one from `S.solar_declination` (a circular orbit), see `orbit_position`."""
function cos_zenith!(
        cos_zenith::AbstractField{NF},
        S::SolarZenithSeason,
        rotation_time::Dates.AbstractDateTime,        # not used, but to keep the same function barrier as SolarZenith
        orbit_time::Dates.AbstractDateTime,
        geometry::AbstractGeometry,
        declination = solar_declination(NF, S, orbit_time),
    ) where {NF}

    (; sinlat, coslat, lat) = geometry
    @boundscheck geometry.spectral_grid.grid == cos_zenith.grid ||
        throw(DimensionMismatch(geometry.spectral_grid.grid, cos_zenith.grid))

    # solar declination angle [radians] changing from tropic of cancer to capricorn
    # throughout the year, from the orbit
    δ = convert(NF, declination)
    sinδ, cosδ = sincos(δ)

    # Launch kernel for seasonal solar zenith calculation
    launch!(
        architecture(cos_zenith), LinearWorkOrder, size(cos_zenith), solar_zenith_season_kernel!,
        cos_zenith, δ, sinδ, cosδ, sinlat, coslat, lat, cos_zenith.grid.whichring
    )
    return nothing
end

# Kernel for seasonal solar zenith calculation (daily average)
@kernel inbounds = true function solar_zenith_season_kernel!(
        cos_zenith,
        δ, sinδ, cosδ, sinlat, coslat, lat, whichring
    )

    ij = @index(Global, Linear)
    j = whichring[ij]
    NF = eltype(cos_zenith)

    # π in the number format: comparing a traced δ (Reactant) with the irrational π would
    # convert π via BigFloat inside the kernel, which doesn't compile for the device
    pi_NF = convert(NF, π)

    ϕ = lat[j]
    h₀ = NF(
        ifelse(
            2 * (abs(δ) + abs(ϕ)) < pi_NF,     # polar day/night?
            acos(clamp(-tan(ϕ) * tan(δ), -one(NF), one(NF))),  # length of day
            ifelse(ϕ * δ > 0, pi_NF, zero(NF))
        )
    )               # polar day if signs are equal, otherwise polar night

    sinϕ, cosϕ = sinlat[j], coslat[j]
    cos_zenith_j = h₀ * sinδ * sinϕ + cosδ * cosϕ * sin(h₀)
    cos_zenith[ij] = cos_zenith_j / pi_NF
end
