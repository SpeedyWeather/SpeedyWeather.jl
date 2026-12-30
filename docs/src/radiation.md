# Radiation

## Radiation as one model component

Shortwave and longwave radiation are bundled into a single model component `model.radiation`.
The default is [`Radiation`](@ref), which holds a `shortwave` and a `longwave` scheme and calls
them in that order for every grid column

```@example radiation
using SpeedyWeather
spectral_grid = SpectralGrid()
radiation = Radiation(spectral_grid; shortwave = TwoBandShortwave(spectral_grid), longwave = OneBandLongwave(spectral_grid))
model = PrimitiveWetModel(spectral_grid; radiation)
model.radiation
```

Either stream can be `nothing` to switch it off, e.g. `Radiation(spectral_grid; shortwave = nothing)`.
The individual schemes are accessed as `model.radiation.shortwave` and `model.radiation.longwave`.
A radiation scheme that computes both streams at once (for example a correlated-k scheme that
shares its gas optics between shortwave and longwave) subtypes `SpeedyWeather.AbstractRadiation`
directly, implements `parameterization!(ij, vars, scheme, model)` for both streams, declares its
variables via `variables(::MyRadiation)` (the standard radiation diagnostics such as `outgoing_longwave`
and `surface_shortwave_down` are those of `variables(::AbstractShortwave)` and `variables(::AbstractLongwave)`),
and is passed as `radiation = MyRadiation(spectral_grid)`.

## Radiation schemes from NumericalRadiation.jl

SpeedyWeather itself includes simple radiation schemes, described in the rest of this page:
a uniform cooling, the Jeevanjee temperature-flux longwave, and one-band longwave and
shortwave schemes with diagnostic clouds. More comprehensive schemes are provided by
[NumericalRadiation.jl](https://github.com/NumericalEarth/NumericalRadiation.jl) through a
package extension that is active as soon as both packages are loaded:

- `ClearSkyEcCKDRadiation`: clear-sky correlated-k gas optics (ecCKD, the gas-optics models of
  ECMWF's ecRad) with 32 or 64 longwave and 32, 64 or 96 shortwave g points, interpolated
  from tabulated coefficients for every column. Longwave and shortwave are solved from one
  gas-optics evaluation, with Rayleigh scattering in the shortwave. CO₂ follows the model's
  greenhouse gases; ozone comes from an analytic default profile until SpeedyWeather has an
  ozone field, other gases are prescribed with the scheme (`mole_fractions`).
- `AnalyticBandLongwave`: NumericalRadiation's analytic 41-band clear-sky longwave scheme of
  [Williams2026](@citet) for water vapour and CO₂, usable as it is as the longwave part of a
  [`Radiation`](@ref); see its
  [documentation](https://NumericalEarth.github.io/NumericalRadiation.jl/dev/) for the
  scheme's parameters.

Both are NumericalRadiation's own scheme types, used like any other SpeedyWeather scheme; the
extension adds constructors from a `SpectralGrid`. Add NumericalRadiation (version 0.2 or
later) with `Pkg.add("NumericalRadiation")`:

```julia
using SpeedyWeather, NumericalRadiation

spectral_grid = SpectralGrid(truncation = 31, nlayers = 8)

# ecCKD for both streams: the reference 32x32 model, or e.g. ClearSkyEcCKDRadiation(spectral_grid, "64x96")
radiation = ClearSkyEcCKDRadiation(spectral_grid)
model = PrimitiveWetModel(spectral_grid; radiation)
simulation = initialize!(model)
run!(simulation, period = Day(10))
simulation.variables.parameterizations.outgoing_longwave

# or the analytic-band longwave next to the default one-band shortwave; keywords are the scheme's
# parameters, e.g. the surface emissivities (SpeedyWeather has no field for them)
longwave = AnalyticBandLongwave(spectral_grid; ocean_emissivity = 0.98, land_emissivity = 0.97)
model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; longwave))
```

Both schemes take CO₂ from the model's `co2` component when present (see
[Greenhouse gases](@ref)). Without it, `AnalyticBandLongwave` uses the default 360 ppm and
`ClearSkyEcCKDRadiation` its own `mole_fractions.CO₂` (280 ppm by default).

The first `ClearSkyEcCKDRadiation` downloads the ecCKD coefficient tables (a lazy artifact of
NumericalRadiation). Its work arrays, optical depths per g point, interface fluxes and the
surface emission, are parameterization variables in the `ecckd` namespace,
`simulation.variables.parameterizations.ecckd`. The scheme is clear-sky, about 3x the cost
of the one-band pair at T31 with 8 layers, and further gases of an ecCKD model are passed as
`mole_fractions = (; CH₄ = 1.8e-6)`; see NumericalRadiation's
[documentation](https://NumericalEarth.github.io/NumericalRadiation.jl/dev/) for the scheme.

!!! warning "Work in progress"
    NumericalRadiation is still in an early stage and not yet fully validated.

## Simple Spectral Model

`SimpleSpectralRadiation` is a clear and cloudy-sky scheme for longwave and shortwave radiation that resolves
the spectrum, but describes the absorption by gases with a few analytic functions of wavenumber
([Williams2026](@citet)) instead of tabulated data. It is a translation of
[python_SSM](https://github.com/AndrewILWilliams/python_SSM), which takes the shortwave H₂O approximation from Roemer et al 2026 [https://www.nature.com/articles/s41612-025-01144-3] and computes both longwave and shortwave in one model component, which replaces
the default [`Radiation`](@ref). It is never used by default

```@example radiation
spectral_grid = SpectralGrid(truncation=32, nlayers=8)
radiation = SimpleSpectralRadiation(spectral_grid)
model = PrimitiveWetModel(spectral_grid; radiation)
model.radiation
```

### Absorption

The mass absorption coefficients of lines are sums of exponentials in wavenumber ``\nu``, the water vapor continuum is constant
within wavenumber ranges

```math
\kappa(\nu) = \sum_i \kappa_i \exp\left(-\frac{|\nu - \nu_i|}{l_i}\right)
```

A layer of pressure thickness ``\Delta p`` contains the mass ``m = r \Delta p / g`` of an absorber with mixing ratio ``r``.
To account for pressure broadening, and for the self broadening and temperature dependence of the continuum, it is scaled to

```math
u_{lines} = m \frac{p}{p_{ref}}, \quad
u_{continuum} = m_{H_2O} \frac{e}{e_s(T_{ref})} \exp(\sigma(T_{ref} - T))
```

with ``p_{ref} = 500~hPa``, ``T_{ref} = 260~K``, ``\sigma = 0.02~K^{-1}`` and vapor pressure ``e``. The optical depth of the layer is
the sum of ``\kappa u`` over the absorbers. Longwave radiation is absorbed by water vapor and CO₂ (which follows the [Greenhouse gases](@ref)),
shortwave radiation by water vapor only. **There is no ozone** (this could be fixed with the addition of another 'triangle'), so the stratosphere is too cold, and there is no shortwave absorption by CO₂.

By default fluxes are computed at 31 wavenumbers in the longwave and 21 in the shortwave. They are spaced inversely proportional to the slope of the
logarithm of the optical depth of a reference column (computed once at initialization), so that they are dense on the flanks of absorption bands. The cost is proportional to
`number_of_wavenumbers_longwave` and `number_of_wavenumbers_shortwave`. The spectroscopic parameters are options too, e.g. for a wider CO₂ band given as (strength, centre, width)

```@example radiation
spectroscopy = SimpleSpectralSpectroscopy(longwave_co2 = [(110, 667, 14)])
radiation = SimpleSpectralRadiation(spectral_grid; spectroscopy, number_of_wavenumbers_longwave = 41)
nothing # hide
```

The wavenumbers depend on the spectroscopy. To compare two spectroscopies on the same wavenumbers pass on a `WavenumberGrid` as
`wavenumbers` to `SimpleSpectralLongwave` and `SimpleSpectralShortwave`.

### Radiative transfer

- Longwave: no scattering, diffusivity factor of 1.64 (required by the two‐stream approximation), assume source that is linear in optical depth within each layer to get an exact solution for each layer.
- Shortwave: Rayleigh scattering and delta-Eddington scaled clouds, two-stream solution of every layer following [MeadorWeaver1980](@citet) and
  the adding method of [ShonkHogan2008](@citet). This is similar to the solution method of RTE-RRTMGP [https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2019MS001621].

Air temperature at the interfaces between layers is interpolated linearly in the logarithm of pressure, and extrapolated to the surface.

### Clouds in the Simple Spectral Model

Clouds are **off by default** (`clouds = NoClouds(spectral_grid)`), so that radiation is clear-sky in both longwave and shortwave.
A planet without clouds reflects much less sunlight. With an interactive ocean expect a warmer climate, unless this is
compensated for, e.g. with a higher surface albedo. Clouds are switched on with

```@example radiation
radiation = SimpleSpectralRadiation(spectral_grid, clouds = DiagnosticClouds(spectral_grid))
nothing # hide
```

which needs humidity and is therefore not available in the `PrimitiveDryModel`. Clouds only absorb and emit in the longwave, and scatter and absorb in the shortwave.
Their optical properties are the same at every wavenumber and for liquid and ice, see `SimpleSpectralCloudOptics`.

**NOTE:** `DiagnosticClouds` does not solve for cloud condensate, which is required for radiative transfer. Hence, we approximate the cloud condensate using cloud albedo, cloud top, and cloud base.
This requires several ad hoc choices and the resulting cloud radiative effects should be treated with caution.

`DiagnosticClouds` provides cloud cover, cloud top and base, and *prescribes* the albedo of clouds, but not how much water they
contain. The water path is therefore chosen such that a cloud reflects this albedo ``A`` for diffuse radiation

```math
W = \frac{4A}{3(1 - A)(1 - g)k}
```

with asymmetry factor ``g = 0.85`` and extinction ``k = 100~m^2/kg``. For the default albedo of 0.43 this is ``W = 0.067~kg/m^2``. The water is distributed over the layers from cloud top to cloud base in proportion to their mass, and also absorbs in the longwave. Stratocumulus clouds are in the layer below the cloud base and cover some of the area that is left by other clouds. Radiation is solved for the clear, cloudy and stratocumulus part of a grid cell separately and averaged by their area.

### Update interval

The scheme is more expensive than the default, so radiation is calculated only once every hour (rounded to a multiple of the time step)
and uses the last heating rates and surface fluxes in between. Change this with
`update_interval`, e.g. `SimpleSpectralRadiation(spectral_grid, update_interval = Hour(3))` or `Second(0)` for every time step.

## Longwave radiation implementations

Currently implemented is

```@example radiation
using InteractiveUtils # hide
using SpeedyWeather
subtypes(SpeedyWeather.AbstractLongwave)
```

See [Parameterizations](@ref) for the general parameterization interface these implement.

## Uniform cooling

Following [PauluisGarner2006](@citet), the uniform cooling of the atmosphere
is defined as

```math
\frac{\partial T}{\partial t} = \begin{cases} - \tau^{-1}\quad&\text{for}\quad T > T_{min} \\
                                            \frac{T_{strat} - T}{\tau_{strat}} \quad &\text{else.} \end{cases}
```

with ``\tau = 16~h`` resulting in a cooling of -1.5K/day for most of the atmosphere,
except below temperatures of ``T_{min} = 207.5~K`` in the stratosphere where a
relaxation towards ``T_{strat} = 200~K`` with a time scale of ``\tau_{strat} = 5~days``
is present.

## Jeevanjee radiation

[JeevanjeeZhou2022](@citet) (Eq. 2) define a longwave radiative flux ``F`` for atmospheric cooling
as (following [SeeleyWordsworth2023](@citet), Eq. 1)

```math
\frac{dF}{dT} = α (T_t - T)
```

The flux ``F`` (in ``W/m^2/K``) is a vertical upward flux between two layers (vertically adjacent) of temperature difference ``dT``. The change of this flux across layers depends on the temperature
``T`` and is a relaxation term towards a prescribed stratospheric temperature ``T_t = 200~K`` with
a radiative forcing constant ``\alpha = 0.025 W/m^2/K^2``. Two layers of identical temperatures
``T_1 = T_2`` would have no net flux between them, but a layer below at higher temperature would
flux into colder layers above as long as its temperature ``T > T_t``. This flux is applied above
the lowermost layer and above, leaving the surface fluxes unchanged. The uppermost layer is tied
to ``T_t`` through a relaxation at time scale ``\tau = 6~h``

```math
\frac{\partial T}{\partial t} = \frac{T_t - T}{\tau}
```

The flux ``F`` is converted to temperature tendencies at layer ``k`` via

```math
\frac{\partial T_k}{\partial t} = (F_{k+1/2} - F_{k-1/2})\frac{g}{\Delta p c_p}
```

The term in parentheses is the absorbed flux in layer ``k`` of the upward
flux from below at interface ``k+1/2`` (``k`` increases downwards, see
[Vertical coordinates and resolution](@ref) and [Sigma coordinates](@ref sigma_coordinates_physics)).
``\Delta p = p_{k+1/2} - p_{k-1/2}`` is the pressure thickness of layer ``k``,
gravity ``g`` and heat capacity ``c_p``.

## OneBandLongwave

Solves the standard two-stream approximation to calculate longwave radiative fluxes
up ``U`` and down ``D`` following [Frierson2006](@citet).

```math
\frac{dU}{d\tau} = (U - B), \qquad \frac{dD}{d\tau} = (B - D)
```

using optical depth ``\tau`` as vertical coordinate. Longwave emittance is
``\sigma T^4`` following Stefan-Boltzmann with emittance of 1. Boundary conditions
are ``U = \sigma T_s^4`` at the surface, i.e. the surface emitting with its surface
temperature ``T_s`` (sea surface temperature, skin or soil temperature); and
``D = 0`` at the top (no longwave radiation from space). Instead of optical depth
we solve these equations using the transmissivity ``t = \exp(-\tau)``.

```math
U_{k-1} = t_k U_k + (1-t_k) σ T_k^4
```

such that the upward flux ``U_k`` of layer ``k`` is reduced by transmissivity
``t_k`` of that layer but increased by longwave emittance going up. Similarly
on the downwards pass

```math
D_{k+1} = t_k D_k + (1-t_k) σ T_k^4
```

Note that the sign change in the differential formulation with optical
depth only occurs because the optical depth as vertical coordinate
strictly increases towards the surface.

To be used like (currently the default anyway, with the Byrne and O'Gorman transmissivity below)

**Stratospheric emission.** A grey scheme with an optical depth that increases like ``\sigma^4``
has an almost transparent stratosphere, which can hardly emit and therefore cannot balance
stratospheric ozone heating (see [`TwoBandShortwave`](@ref "TwoBandShortwave: Two-band shortwave radiation with diagnostic clouds and ozone")).
Following the stratospheric correction in Fortran SPEEDY, the stratosphere ``p < p_s`` (`stratosphere_pressure`,
default 140 hPa) additionally emits ``\epsilon_s \sigma T_k^4`` directly to space

```math
E_k = \epsilon_s \frac{\Delta p_k^s}{p_s} \sigma T_k^4
```

with ``\Delta p_k^s`` the pressure overlap of layer ``k`` with the stratosphere and
``\epsilon_s`` = `stratospheric_emissivity` (0.05 for `OneBandLongwave`, 0 for `OneBandGreyLongwave`).
This emission cools the stratospheric layers and is added to the outgoing longwave radiation.
It represents emission in the centre of the CO₂ band, which a single grey band lacks.

To be used like (currently the default anyway)

```@example radiation
spectral_grid = SpectralGrid()
longwave = OneBandLongwave(spectral_grid)
model = PrimitiveWetModel(spectral_grid; radiation = Radiation(spectral_grid; longwave))
model.radiation.longwave
```

The transmissivity is defined as in [Frierson2006](@citet)
using the following parameters

```@example radiation
FriersonLongwaveTransmissivity(spectral_grid)
```

to compute

```math
\tau_0 = \tau_{0e} + (\tau_{0p} - \tau_{0e}) \sin^2 \theta
```

with surface values of optical depth at the equator ``\tau_{0e}`` and
at the poles ``\tau_{0p}`` and a transition in between with
latitude ``\theta``. Then the optical depth changes in the vertical
as

```math
\tau = \tau_0 \left[ f_l \left( \frac{p}{p_s} \right) + (1 - f_l) \left( \frac{p}{p_s} \right)^4 \right]
```

For details see [Frierson2006](@citet). The default constants differ from Frierson's
(``\tau_{0e} = 6``, ``\tau_{0p} = 1.5``, ``f_l = 0.1``): ``\tau_0`` is 1.4x larger and ``f_l = 0.25``
to avoid a too cold planet with the `TwoBandShortwave` radiation.

Use the Frierson transmissivity, which prescribes the optical depth independent of humidity and CO₂, with

```@example radiation
longwave = OneBandLongwave(spectral_grid, transmissivity = FriersonLongwaveTransmissivity(spectral_grid))
```

### Humidity- and CO₂-dependent transmissivity

The default `ByrneOGormanLongwaveTransmissivity` follows [ByrneOGorman2013](@citet)
(as also used in Isca). The optical depth of layer ``k`` is

```math
d\tau_k = \left( a + c \ln \frac{\mathrm{CO_2}}{\mathrm{CO_2}_r} + b q_k \right) \frac{\Delta p_k}{p_0}
```

with dry absorption ``a``, CO₂ sensitivity ``c`` relative to the reference concentration
``\mathrm{CO_2}_r = 360`` ppm (the default CO₂, `SpeedyWeather.DEFAULT_CO2`), water vapor absorption ``b``, specific humidity ``q_k``, the pressure
thickness ``\Delta p_k`` of layer ``k`` and reference pressure ``p_0`` (from `model.atmosphere`).
CO₂ is taken from `model.greenhouse_gases.co2` (see [Greenhouse gases](@ref)) so that the optical depth
responds to both the model's humidity (a water vapor feedback) and CO₂. The parameters are

```@example radiation
ByrneOGormanLongwaveTransmissivity(spectral_grid)
```

With Byrne and O'Gorman's values ``a = 0.8678`` and ``b = 1997.9`` the water vapor feedback runs away
together with the `TwoBandShortwave` radiation. The defaults ``a = 1.45`` and ``b = 750`` are tuned for stable
long integrations and a global energy budget close to observations ([Wild et al., 2013](https://doi.org/10.1007/s00382-012-1569-8)) at T32L8:
a global mean sea surface temperature of about 291.5 K, 397 W/m² of surface longwave emission
and 314 W/m² of downward longwave radiation at the surface. Because the longwave radiation does not include
clouds, the latter matches the observed clear-sky rather than the all-sky value (342 W/m²).

## [Solar zenith angle, length of day and year](@id zenith)

The incoming solar radiation depends on the cosine of the solar zenith angle, which
in turn depends on where the planet is in its daily rotation and in its orbit
around the sun. Both are controlled through the planet

```@example radiation
using Dates
spectral_grid = SpectralGrid(truncation=32, nlayers=8)
planet = Earth(spectral_grid, length_of_day=Hour(24), length_of_year=Day(365)+Hour(6))
```

`length_of_day` is the time the planet takes for one rotation about its own axis
(controlling the daily cycle) and `length_of_year` the time for one orbit around
the sun (controlling the seasonal cycle). Both are `Dates` periods, so
`Hour(24)`, `Day(1)` or `Second(86400)` are equivalent, and both are completely
independent of the model's time step and of the simulation time you pass to
[`run!`](@ref). A planet with a 10-day-long day and an Earth-length year is just

```@example radiation
planet = Earth(spectral_grid, length_of_day=Day(10), length_of_year=Day(365))
```

### Orbit and rotation time

Internally, SpeedyWeather does *not* stretch the calendar to achieve this.
`Dates` is inherently tied to the Earth calendar: a "month" or a "leap year"
only means something for Earth, and a 10-day-long day would make `DateTime`
meaningless. Instead, the clock carries two additional times alongside the
model time

- `rotation_time` advances the daily cycle,
- `orbit_time` advances the seasonal cycle.

Both start synchronized with the model time and then run *faster, slower or even
backwards* relative to it, at a rate set by the ratio of Earth's day/year to the
planet's. So a day that is 10x longer than Earth's makes `rotation_time` tick at
1/10 of the model time:

```@example radiation
planet = Earth(spectral_grid, length_of_day=Day(10), length_of_year=Day(365))
model = PrimitiveWetModel(spectral_grid; planet)
simulation = initialize!(model, time=DateTime(2000, 1, 1))
run!(simulation, period=Day(1))

clock = simulation.variables.prognostic.clock
canonicalize(clock.rotation_time - clock.start)   # 2.4h of rotation in 1 day of model time
```

while the orbit time keeps up with the model time almost exactly, because this
planet's year is only 6 hours shorter than Earth's:

```@example radiation
canonicalize(clock.orbit_time - clock.start)
```

The solar zenith angle is then computed from `rotation_time` and `orbit_time`,
never from the model time directly. The year and hour angles that enter it always
run continuously from 0 to 2π with no jump at midnight or at the New Year --
including across leap years, where the length of the year is taken to be the
actual length of that year (365 or 366 days).

A negative `length_of_day` makes the planet rotate backwards, so the sun rises in
the west. A very long one approximates a tidally locked planet:

```@example radiation
planet = Earth(spectral_grid, length_of_day=Second(typemax(Int)))
```

Zero is not allowed for either (that would be an infinitely fast rotation or
orbit) and throws an error -- switch the respective cycle off instead, see below.

### Switching the cycles off

`daily_cycle` and `seasonal_cycle` control whether these cycles are resolved at all

```@example radiation
planet = Earth(spectral_grid, daily_cycle=false)
model = PrimitiveWetModel(spectral_grid; planet)
typeof(model.solar_zenith).name.name
```

With `daily_cycle=false` a `SolarZenithSeason` is used, which applies the
daily *average* insolation and so ignores `rotation_time` entirely -- useful to
avoid resolving a daily cycle you do not care about. With `seasonal_cycle=false`
the season is instead held fixed at the initial time of the simulation.
Note that these are independent of `length_of_day` and `length_of_year`: the
lengths say how fast the cycles run, these switches say whether they run.

### Other orbital parameters

Two further planet parameters feed into the zenith angle: `axial_tilt` [˚], the
tilt of the rotation axis with respect to the orbit, which sets the amplitude of
the seasonal cycle, and `equinox`, the time of the spring equinox, which sets its
phase (only the month and day matter, not the year). `solar_constant` [W/m²]
scales the total incoming radiation.

### Eccentric orbits

By default the orbit is elliptical, `planet.orbit = KeplerOrbit()`, with present-day
Earth's eccentricity and longitude of perihelion. A circular orbit, `CircularOrbit()`,
keeps the Sun–planet distance constant and takes the solar declination from the zenith's
`solar_declination`, as before this option existed. An elliptical orbit is set with a `KeplerOrbit`

```@example radiation
orbit = KeplerOrbit(spectral_grid, eccentricity=0.0167, longitude_of_perihelion=282.9)
planet = Earth(spectral_grid; orbit)
```

`eccentricity` is the orbit's eccentricity e (0 ≤ e < 1) and `longitude_of_perihelion` [˚]
the true solar longitude at perihelion, measured from the vernal equinox, which
sets where perihelion falls in the year (precession). `KeplerOrbit` can represent any
elliptical orbit, but its defaults are present-day Earth (as above), with perihelion in
early January. Note that `KeplerOrbit()` is almost identical to `CircularOrbit()` in the
solar declination but not in insolation, see below. Following the PMIP protocol,
the vernal equinox stays fixed at `planet.equinox`, so precession moves perihelion
through the calendar.

Once per time step, before the zenith angle, the solar zenith computes the orbit position
from `orbit_time`: Kepler's equation for the eccentric anomaly E, the true anomaly and solar
longitude λ, the solar declination sin(δ) = sin(tilt)·sin(λ) and the distance factor
(a/r)² = 1/(1 - e cos E)². The orbit defines the variables it needs: a `KeplerOrbit` stores
the distance factor as the scalar `solar_distance_factor` in `vars.parameterizations`, a
`CircularOrbit` stores nothing. The shortwave schemes multiply `solar_constant` by
`solar_distance_factor(vars)`, which is 1 when no such variable exists, so the incoming
radiation varies by a factor ((1+e)/(1-e))² between aphelion and perihelion,
about 7% (±46 W/m²) for Earth. Averaged over an orbit, the factor is 1/√(1 - e²), so an
eccentric orbit also receives slightly more energy in the annual mean.

A `KeplerOrbit` computes the solar declination itself, so the solar zenith's
`solar_declination` is not used (a warning is shown at initialization if it isn't the
default `SinSolarDeclination`). The equation of time (`SolarTimeCorrection`) is still that
of present-day Earth, not derived from the orbit, so for strongly eccentric orbits the
daily cycle (sunrise and sunset times) is slightly off.

The Last Interglacial orbit about 127,000 years ago (PMIP4's `lig127k`), with a
larger eccentricity and perihelion just after the northern summer solstice, is

```@example radiation
orbit = KeplerOrbit(spectral_grid, eccentricity=0.0394, longitude_of_perihelion=95.4)
planet = Earth(spectral_grid; axial_tilt=24.04, orbit)
```

!!! note "Calendar effect"
    With a fixed vernal equinox, eccentric orbits change the length of the seasons
    (Kepler's second law), so calendar-month means sample slightly different parts of
    the orbit than for a circular orbit. This "calendar effect" is not corrected for.

## Shortwave radiation

The surface albedo used by the shortwave radiation schemes is a separate model component,
`model.albedo`, see [Albedo](@ref). Currently implemented shortwave schemes:

```@example radiation
using SpeedyWeather
subtypes(SpeedyWeather.AbstractShortwave)
```

## TwoBandShortwave: Two-band shortwave radiation with diagnostic clouds and ozone

`TwoBandShortwave` is the default shortwave radiation in `PrimitiveWetModel` and follows Fortran SPEEDY
[Molteni2003](@citep) as in [speedy.f90](https://github.com/samhatfield/speedy.f90). It uses the same
diagnostic clouds as `OneBandShortwave` (see below), but splits the incoming solar radiation into two bands

- a visible band (95%, `1 - near_infrared_fraction`) that is absorbed by ozone in the stratosphere,
  by dry air, aerosols, water vapor and clouds, reflected by clouds at the top of the cloud-top layer,
  by stratocumulus clouds at the top of the boundary layer and by the surface albedo,
- a near-infrared band (5%, `near_infrared_fraction`) that is only absorbed by water vapor
  (strongly, `absorptivity_water_vapor_near_infrared`). It bypasses the cloud reflection and
  is fully absorbed at the surface, i.e. not reflected by the surface albedo.

The transmissivities of both bands are computed by `TwoBandShortwaveTransmissivity` with
the same zenith angle correction factor ``\mu`` as `BackgroundShortwaveTransmissivity` below,
but with separate absorptivities for the visible and the near-infrared band. Clouds absorb from
the cloud top down to the cloud base, so never in the boundary layer.

**Ozone:**
The ozone absorption is a separate component, `SeasonalOzone` (default) or `NoOzone`.
`SeasonalOzone` absorbs a fraction of the top-of-atmosphere shortwave flux ``F_0`` in the upper
(``p < 50`` hPa) and lower (``50 < p < 140`` hPa) stratosphere

```math
\Delta F^{O_3}_\text{upper} = \frac{1}{2}\epsilon \, \mu F_0, \quad
\Delta F^{O_3}_\text{lower} = 0.4\epsilon \left(1 + \max\left(0, -\frac{\delta}{|\delta_{\max}|}\right)\sin\phi + 1.8 P_2(\sin\phi)\right) \mu F_0
```

with ``\epsilon = 0.02``, latitude ``\phi`` and the second Legendre polynomial ``P_2(x) = (3x^2-1)/2``.
The seasonal cycle uses the solar declination ``\delta`` of the [solar zenith angle](@ref zenith)
normalized by the planet's `axial_tilt` ``\delta_{\max}``, so it is synchronized with the planet's
orbit (`length_of_year`, `equinox`, `axial_tilt`, `seasonal_cycle`). For Earth,
``-\delta/\delta_{\max} = \cos\alpha`` with ``\alpha`` the angle of the year from the northern
winter solstice as in SPEEDY.
There is more ozone absorption towards the poles and in the northern hemisphere during its winter.
The absorption is distributed across model layers by their overlap with these pressure intervals,
so that stratospheric heating rates don't increase over high orography where the upper σ-layers are thinner.

```@example radiation
spectral_grid = SpectralGrid(truncation=31, nlayers=8)
shortwave = TwoBandShortwave(spectral_grid, ozone=NoOzone(spectral_grid))
model = PrimitiveWetModel(spectral_grid; radiation=Radiation(spectral_grid; shortwave))
model.radiation.shortwave
```

## OneBandShortwave: Single-band shortwave radiation with diagnostic clouds

The `OneBandShortwave` scheme provides a single-band (broadband) shortwave radiation parameterization,
including diagnostic cloud effects following [KucharskiMolteniBracco2006](@citep). For dry models without water vapor, use
`OneBandGreyShortwave` instead, which automatically disables cloud effects and uses transparent
transmissivity ``t=1``.

**Key differences:**

- `OneBandShortwave`: Includes diagnostic clouds, water vapor absorption, and atmospheric transmissivity effects (for wet models)
- `OneBandGreyShortwave`: No clouds, transparent atmosphere (for dry models)

**Cloud diagnosis:**
Cloud properties are diagnosed from the relative humidity and total precipitation in the atmospheric column.
Clouds only form in the free troposphere: layers between the tropopause (``\sigma \geq`` `σ_tropopause`,
default 0.14) and the top of the boundary layer (``\sigma \leq`` `σ_boundary_layer`, default 0.9).
These σ-boundaries are the half levels of Fortran SPEEDY's 8 layers, where the top two layers are the
stratosphere and the lowest is the boundary layer, and they generalize this to any number of layers.
Clouds never reach the surface layer. The cloud base is the lowest layer above the boundary layer.
Among all free-tropospheric layers with $Q_k > Q_{cl}$ (this threshold does not apply to the
cloud base layer, as in SPEEDY) the one with the largest relative humidity $\mathrm{RH}_{\max}$ is found.
The cloud top is the higher (smaller ``k``) of this layer and the top of convection or large-scale
condensation, restricted to the free troposphere.
The cloud cover (CLC) is then given by

```math
\mathrm{CLC} = \min\left[1,\ w_{pcl} \sqrt{\min(p_{mcl}, P_{lsc} + P_{cnv})}+ \min\left(1, \frac{\mathrm{RH}_{\max} - \mathrm{RH}_{cl}}{\mathrm{RH}'_{cl} - \mathrm{RH}_{cl}}\right)^2\right]
```

where $w_{pcl}$ and $p_{mcl}$ are parameters, $P_{lsc}$ and $P_{cnv}$ are [large-scale](@ref "Large-scale precipitation")
and [convective](@ref "Convective precipitation") precipitation (rain and snow),
and $\mathrm{RH}_{cl}$ is a threshold. Precipitation is in mm/day.

With many layers, the maximum relative humidity over the free troposphere increases with the number of layers:
there are more samples, thin humid layers are no longer averaged out, and the cloud base layer sits right at the
humid top of the boundary layer. With
`DiagnosticClouds(spectral_grid, humidity_smoothing = HumiditySmoothing(spectral_grid, thickness = 1/8))`
(`1/8` is the thickness of a layer at L8) $\mathrm{RH}_{\max}$ is the maximum of the relative humidity averaged
(weighted by the pressure thickness of the layers) over a σ window of that thickness centred on each layer.
Only layers whose window lies fully above `σ_boundary_layer` are then candidates, and the ``Q_{cl}`` exemption
applies to the lowest of them. This makes the cloud cover approximately independent of the number of layers;
the default `NoHumiditySmoothing()` uses each layer's own relative humidity as in SPEEDY.

**Stratocumulus clouds:**
Stratocumulus cloud cover over oceans is parameterized based on boundary layer static stability
``\mathrm{GSE}_N = (s_{b} - s_N)/(\Phi_{b} - \Phi_N)``, the vertical gradient of dry static energy
``s = c_pT + \Phi`` between the cloud base layer ``b`` and the surface layer ``N`` (the lowest two layers
with 8 layers) normalized by their geopotential difference
(0 for a dry adiabatic, 1 for an isothermal lower atmosphere):

```math
\mathrm{CLS} = F_{ST} \max(\mathrm{CLS}_{\max} - \mathrm{CLC}, 0)
```

with

```math
F_{ST} = \max\left(0, \min\left(1, \frac{\mathrm{GSE}_N - \mathrm{GSES}_0}{\mathrm{GSES}_1 - \mathrm{GSES}_0}\right)\right)
```

Over land, the stratocumulus cover $\mathrm{CLS}$ is further modified to be proportional to the surface relative humidity
with a minimum cover $\mathrm{CLS}_{\min,L}$ (`stratocumulus_cover_min_land`):

```math
\mathrm{CLS}_L = \max(\mathrm{CLS}, \mathrm{CLS}_{\min,L}) \cdot \mathrm{RH}_N
```
where $\mathrm{RH}_N$ is the surface (lowest model layer) relative humidity.

**Radiative transfer:**
The incoming solar flux at the top of the atmosphere is computed from astronomical formulae. Shortwave radiation is propagated downward through each layer using a transmissivity $\tau_{k}^{SR}$, which depends on zenith angle, layer depth, humidity, and cloud properties:

```math
F_{k+h}^{\downarrow, SR} = F_{k-h}^{\downarrow, SR} \, \tau_k^{SR}
```

In the cloud-top layer, cloud reflection is included:

```math
F_{k+h}^{\downarrow, SR} = F_{k-h}^{\downarrow, SR} (1 - A_{cl} \, \mathrm{CLC}) \, \tau_{k}^{SR}
```

Ozone absorption in the upper ($k=1$) and lower ($k=2$) stratosphere is applied inside the layer loop, depositing the absorbed energy as a temperature tendency in those layers:

```math
F_{k+h}^{\downarrow, SR} = (F_{k-h}^{\downarrow, SR} - \Delta F_k^{ozone}) \, \tau_{k}^{SR}, \quad k \in \{1, 2\}
```

where $\Delta F_k^{ozone}$ is a prescribed fraction of the TOA solar flux $F_0^{\downarrow, sol}$.

At the surface, stratocumulus reflection and surface albedo are applied:

```math
F_{N+h}^{\downarrow, SR} = F_{N-h}^{\downarrow, SR} (1 - A_{cls} \, \mathrm{CLS}) \, \tau_{N}^{SR}
```

The upward flux at the surface is

```math
F_{s}^{\uparrow, SR} = F_{s}^{\downarrow, SR} \, A_s
```

and is propagated upward as

```math
F_{k-h}^{\uparrow, SR} =  F_{k+h}^{\uparrow, SR} \, \tau_{k}^{SR}
```

Cloud reflection $F^{\uparrow, cloud}$ is re-added to the upward beam at the cloud-top layer. The final upward flux leaving the atmosphere is stored as `outgoing_shortwave` (OSR) and represents the **total** TOA-outgoing SW: cloud reflection + stratocumulus reflection + surface albedo reflection, all after partial attenuation by water vapor on the return path.

**Key features:**

- Single-band (broadband) shortwave radiative transfer
- Cloud reflection and absorption parameterized using diagnosed cloud cover
- Surface albedo can vary between land and ocean
- Top-of-atmosphere insolation set by the solar constant and zenith angle
- Designed for use in idealized and moist atmospheric simulations

### Usage

To use the OneBandShortwave scheme, construct your model as follows and run as usual.

**For wet models (with water vapor and clouds):**

```@example radiation
using SpeedyWeather, CairoMakie
spectral_grid = SpectralGrid(truncation=32, nlayers=8)
model = PrimitiveWetModel(spectral_grid; radiation=Radiation(spectral_grid; shortwave=OneBandShortwave(spectral_grid)))
simulation = initialize!(model)
run!(simulation, period=Week(1))

# get surface shortwave radiation down
ssrd = simulation.variables.parameterizations.surface_shortwave_down
heatmap(ssrd,title="Surface shortwave radiation down [W/m^2]")
save("ssrd.png", ans) # hide
nothing # hide
```

![Surface shortwave radiation down](ssrd.png)

```@example radiation
osr = simulation.variables.parameterizations.outgoing_shortwave
heatmap(osr,title="Outgoing shortwave radiation [W/m^2]")
save("osr.png", ans) # hide
nothing # hide
```

![Outgoing shortwave radiation](osr.png)

**For dry models (no water vapor or clouds):**

Use `OneBandGreyShortwave` instead, which automatically uses `NoClouds` and `TransparentShortwaveTransmissivity`:

```@example radiation
using SpeedyWeather, CairoMakie
spectral_grid = SpectralGrid(truncation=32, nlayers=8)
model = PrimitiveDryModel(spectral_grid; radiation=Radiation(spectral_grid; shortwave=OneBandGreyShortwave(spectral_grid), longwave=OneBandGreyLongwave(spectral_grid)))
simulation = initialize!(model)
run!(simulation, period=Week(1))

# The shortwave fluxes can be visualised
ssrd = simulation.variables.parameterizations.surface_shortwave_down
heatmap(ssrd, title="Surface shortwave radiation (dry model) [W/m^2]")
save("ssrd_dry.png", ans) # hide
nothing # hide
```

![Surface shortwave radiation (dry model)](ssrd_dry.png)

### Parameterization options

The `OneBandShortwave` scheme includes several configurable components:

#### Cloud schemes

The cloud scheme can be specified when constructing the radiation scheme:

- `DiagnosticClouds(spectral_grid)` (default): Diagnoses clouds from humidity and precipitation
- `NoClouds(spectral_grid)`: No clouds (used in `OneBandGreyShortwave`)

#### Transmissivity schemes

The atmospheric transmissivity can be calculated using:

- `BackgroundShortwaveTransmissivity(spectral_grid)` (default): Fortran SPEEDY-based transmissivity with zenith correction and absorption by aerosols, water vapor, and clouds
- `TransparentShortwaveTransmissivity(spectral_grid)`: Transparent atmosphere (used in `OneBandGreyShortwave`)

##### BackgroundShortwaveTransmissivity

For each layer ``k``, the transmissivity is

```math
\tau_k^{SR} = \exp\left(-\mu \, \Delta\sigma_k \, \frac{p_s}{10^5} \, \left[a_{dry} + a_{aer}\,\sigma_k^2 + a_{wv}\,q_k + a_{cl}(q_\mathrm{base})\,\mathrm{CLC}\right]\right)
```

with

- ``\mu = 1 + a_{zen}(1-\cos\theta)^{n_{zen}}`` (zenith-path correction; ``\theta`` is the zenith angle)
- ``\Delta\sigma_k = \sigma_{k+1} - \sigma_k`` from the half-levels in the grid geometry
- ``p_s`` the column surface pressure
- ``a_{dry}`` dry-air absorptivity (`absorptivity_dry_air`)
- ``a_{aer}`` aerosol absorptivity (`absorptivity_aerosol`), scaled by ``\sigma_k^2`` when `aerosols = true`
- ``a_{wv}`` water-vapor absorptivity (`absorptivity_water_vapor`) times specific humidity ``q_k``
- ``a_{cl}(q_\mathrm{base}) = \min(a_{cl,base} q_\mathrm{base}, a_{cl,limit})`` cloud absorptivity added below the diagnosed cloud top, scaled by cloud cover ``\mathrm{CLC}``

All absorptivity coefficients are per ``10^5`` Pa. The resulting ``\tau_k^{SR}`` values are computed once per column and reused for both the downward and upward sweeps in `OneBandShortwaveRadiativeTransfer`.

##### TransparentShortwaveTransmissivity details

Sets ``\tau_k^{SR} = 1`` for all layers and bands, effectively skipping atmospheric attenuation while still computing surface and cloud reflections in the radiative transfer step.

#### Stratocumulus clouds

The `DiagnosticClouds` scheme includes a `use_stratocumulus` flag (default: `true`) that enables the diagnostic stratocumulus cloud parameterization over oceans:

```@example radiation
using SpeedyWeather, CairoMakie

spectral_grid = SpectralGrid()
sw_no_sc = OneBandShortwave(spectral_grid, clouds = DiagnosticClouds(spectral_grid; use_stratocumulus=false))

model = PrimitiveWetModel(spectral_grid; radiation=Radiation(spectral_grid; shortwave=sw_no_sc))
sim = initialize!(model)
run!(sim, period=Day(5))
ssrd = sim.variables.parameterizations.surface_shortwave_down
heatmap(ssrd, title="No stratocumulus clouds [W/m^2]")
save("oneband_no_stratocumulus.png", ans) # hide
nothing # hide
```

![No stratocumulus clouds](oneband_no_stratocumulus.png)

## Greenhouse gases

Greenhouse gas concentrations can be prescribed as time-varying scalar quantities and are
tracked as [prognostic variables](@ref "Prognostic variables"). For example, an `ExponentialCO2`
concentration is fitted to the Keeling curve. To customise or add greenhouse gases, pass a
`NamedTuple` of gas objects to `greenhouse_gases`. The key of the named tuple will be used for the variable name, so `co2 = ..., carbon_dioxide = ...` can co-exist.

```@example radiation
spectral_grid = SpectralGrid(truncation=32, nlayers=8)

# constant CO2 at 420 ppm
model = PrimitiveWetModel(spectral_grid; greenhouse_gases = (; co2 = CO2(spectral_grid, 420)))
simulation = initialize!(model)
simulation.variables.prognostic.greenhouse_gases.co2[]
```

A CO2 concentration that increases exponentially over time:

```@example radiation
co2 = ExponentialCO2(spectral_grid)
```

Step-change scenarios are also available: `TwoTimesCO2` and `FourTimesCO2` double or
quadruple the default CO2 of 360 ppm at a given date (default: year 2000). Any callable
`f(t::DateTime) -> concentration_in_ppm` can be wrapped in `CO2(f)` for a fully
custom trajectory.

By default, the primitive equation models have a constant `co2 = CO2(spectral_grid)` at
360 ppm, about the concentration in the year 2000, the default start date of the model clock.
This is also the `reference_co2` of `ByrneOGormanLongwaveTransmissivity`, so its dry optical
depth is `dry_absorption` by default. Use `greenhouse_gases = (;)` or `nothing` to remove it.

!!! warning "Only some radiation schemes are CO2-aware"
    The default `ByrneOGormanLongwaveTransmissivity` uses `greenhouse_gases.co2`: its dry optical
    depth grows logarithmically with CO2. `SimpleSpectralRadiation` uses it in its longwave. `FriersonLongwaveTransmissivity` and the shortwave schemes
    do not use it, so with them, changing CO2 has no effect on the radiative fluxes.
