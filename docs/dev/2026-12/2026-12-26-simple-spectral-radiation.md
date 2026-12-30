# Simple Spectral Model: optional longwave and shortwave radiation with clouds

> Status: **in progress**. Implemented, tested on CPU and Metal; the treatment of clouds is a first version, to be discussed.

Date of initial draft: 2026-12-26

Base revision: 791bda80eb997a94c6fbd82be1f055091b81138f

## Originating prompt

> Take the code here (https://github.com/AndrewILWilliams/python_SSM/) and rewrite it in Julia as an optional radiation
> module for SpeedyWeather.jl, give me the files you generated that would become a PR for SpeedyWeather.jl

## Revision log

> it should be a longwave + shortwave + clouds scheme. We can discuss how to port the existing diagnostic clouds over

- One component `SimpleSpectralRadiation <: AbstractRadiation` instead of separate longwave and shortwave schemes, so that clouds
  are diagnosed once and act on both streams.

> Run the radiation once every hour, not every timestep

- `update_interval = Hour(1)`, heating rates are stored and applied on every time step.

> Make the default wavenumber = 31 for longwave and = 21 for shortwave

- Separate options `number_of_wavenumbers_longwave` and `number_of_wavenumbers_shortwave`. The global means and timings below, and the comparison
  with python_SSM, are with 41 wavenumbers in each.

> Make NoClouds the default, update the docs and tests to match

- Clear-sky by default, because coupling `DiagnosticClouds` needs ad hoc choices, see Clouds below. `clouds = DiagnosticClouds(spectral_grid)` switches
  clouds on. The global means and timings below for "SSM" are with `DiagnosticClouds`.

This plan was written alongside the implementation, not before it. It has not been signed off by a human.

## Problem description

The included schemes have one or two bands. NumericalRadiation.jl provides spectral schemes as an extension, but these are clear-sky
(`ClearSkyEcCKDRadiation`, `AnalyticBandLongwave`). There is no scheme that resolves the spectrum and includes clouds in both streams.

## Background

python_SSM (commit 19adaac) implements the Simple Spectral Model of Williams (2026, doi:10.1029/2025MS005405) for longwave, with the shortwave
and cloud optics of RTE-RRTMGP's SSM. `AnalyticBandLongwave` of NumericalRadiation.jl is an implementation of the longwave part of the same paper, so there
is some overlap.

## Summary of changes

- `parameterizations/radiation/simple_spectral/`: `spectroscopy.jl` (absorption coefficients, wavenumber grids), `clouds.jl`,
  `longwave.jl`, `shortwave.jl`, `radiation.jl` (component, absorber amounts, update interval). No new dependencies: FastGaussQuadrature
  was already listed in `Project.toml`. The default radiation is unchanged.
- Differences to python_SSM:
  - Gravity, heat capacity, molar masses, solar constant and CO₂ are those of the model. Surface emissivity 0.98 as in `OneBandLongwave` (python_SSM: 1).
  - Interface temperatures are not an input but interpolated in log(pressure).
  - Temperatures outside of the Planck table (100-400 K) are clamped instead of throwing an error.
  - Two-stream solution in terms of absorption and scattering optical depths, which avoids the rounding error of `1 - ω` in Float32.
  - Not translated: spectrally resolved output.

### Clouds

`DiagnosticClouds` provides cover, top, base and albedo, the SSM needs a water path. It is diagnosed such that a cloud reflects the prescribed albedo, and distributed
from cloud top to base by mass. Stratocumulus is a third, non-overlapping region in the layer below the cloud base. Open questions:

1. Longwave: a cloud from top to base with this water is nearly black, with the full cloud cover that was tuned for the shortwave. Clouds reduce the outgoing
   longwave radiation by ≈66 W/m² (table below), more than twice the ≈26 W/m² commonly quoted from observations.
2. Should the water path be prescribed, or depend on humidity or temperature?
3. Should high and low clouds have different water paths?

## Testing and verification

- 60 random columns, clear and cloudy, against python_SSM: fluxes agree within 1e-8 W/m² (Float64) and 3e-4 W/m² (Float32). Two columns are in the unit tests.
- Unit tests for energy conservation, night, CO₂, clouds, single-precision accuracy of the solvers, update interval, wet and dry model.
- Metal (Apple M4) agrees with CPU within 3e-4 W/m², see `test/GPU/simple_spectral_radiation.jl`. CUDA, AMDGPU, Reactant and Enzyme were not tested.

Global means at T32L8 [W/m²] and temperature of the uppermost layer, mean of days 121-150 of one simulation each. The simulations are not in equilibrium and nothing was tuned:

| | outgoing longwave | reflected shortwave | surface longwave down | surface shortwave down | T (layer 1) |
|---|---|---|---|---|---|
| default | 240.4 | 107.5 | 307.3 | 186.4 | 222 K |
| SSM | 212.3 | 133.7 | 331.4 | 204.1 | 174 K |
| SSM, no clouds | 278.3 | 65.3 | 280.5 | 279.9 | 174 K |

Time per time step of `PrimitiveWetModel` with 8 layers on an Apple M4 [ms], median of 3 runs in Float32:

| | default | SSM, hourly | SSM, every time step |
|---|---|---|---|
| GPU T32 | 4.1 | 5.7 (1.4x) | 8.2 (2.0x) |
| GPU T64 | 4.4 | 7.5 (1.7x) | 13.6 (3.1x) |
| GPU T128 | 12.5 | 17.0 (1.4x) | 37.3 (3.0x) |
| CPU T32 | 4.8 | 31.0 (6.4x) | 55.8 (11.5x) |
| CPU T64 | 19.2 | 83.5 (4.3x) | 242.5 (12.6x) |

## Documentation changes

Section "Simple Spectral Model" in `docs/src/radiation.md`, two references.

## Known limitations

- No ozone and no shortwave absorption by CO₂. The stratosphere is ≈50 K colder than with the default radiation.
- `update_interval` is rounded to time steps: at T32 (40 min) radiation is calculated every 80 min.
- Shortwave fluxes are held constant between calculations, not scaled with the solar zenith angle.
- Between calculations the output variable `cloud_top` holds the value from precipitation only.

## Future work

- Ozone, e.g. from `SeasonalOzone`.
- Performance on CPU: solve layers above the cloud top only once for all regions, vectorize over wavenumbers.
