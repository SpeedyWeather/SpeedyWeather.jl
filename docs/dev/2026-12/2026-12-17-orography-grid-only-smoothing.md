# Orography in grid space only, smoothed by default also with `set!`

> Status: **completed**. `surface_geopotential` removed from all orographies, `set!` smooths orography by default.

Date of initial draft: 2026-12-17

Base revision: a75c5d9308cf89277d8ca99d4813c13cb9acc7ac

## Originating prompt

> Can you look at issue 1481? I just commented on this, can you implement my suggestions as a PR
> and link the issue? Don't change the smoothing for now, just make sure that orography experiences
> smoothing by default and also when using set! with the option to switch smoothing off for set!
> or alter it's parameters

## Revision log

- `NoOrography`/`ManualOrography` have a single field after the removal, which makes the generic
  `AbstractOrography(spectral_grid)` constructor ambiguous with the `@kwdef` positional one:
  added explicit `SpectralGrid` constructors for both.

## Problem description

Issue #1481: after `set!(model, orography = ...)` the grid orography `orography.orography` holds
the field as given while `orography.surface_geopotential` held its spectral truncation, so the two
described different surfaces. With #1381 the dynamics no longer use `surface_geopotential` at all:
orography only lives in grid space (surface boundary condition for the geopotential, added to the
Bernoulli potential before the transform). The inconsistency is therefore resolved by removing
`surface_geopotential`. What remains is that `EarthOrography` smooths its orography at
`initialize!`, but `set!` did not smooth at all.

## Background

`EarthOrography.initialize!` smoothed in spectral space with `spectral_smoothing!` controlled by
`smoothing`, `smoothing_power`, `smoothing_strength`, `smoothing_fraction`, then transformed back.
`set!` transformed the grid field to spectral into `surface_geopotential` only.

## Summary of changes

- Remove `surface_geopotential` from `NoOrography`, `ManualOrography`, `ZonalRidge`,
  `EarthOrography`, the generic constructor and `Adapt.adapt_structure`.
- New `smooth_orography!(orography, spectral_transform; smoothing, smoothing_power,
  smoothing_strength, smoothing_fraction)` holding exactly the previous `EarthOrography` smoothing
  (spectral round trip + `spectral_smoothing!`); `EarthOrography.initialize!` calls it.
- New `smoothing_parameters(orog)`: the orography's own smoothing fields if present, otherwise
  `DEFAULT_OROGRAPHY_SMOOTHING` (the `EarthOrography` defaults, smoothing on).
- `set!(orography, ...)` and `set!(model; orography, ...)` smooth by default with those parameters;
  overridable per call via `smoothing = false` or the other three keywords.
- `ZonalRidge` (analytic, smooth) is not smoothed at `initialize!`, as before.

## Testing and verification

- `test/dynamics/orography.jl`: no `surface_geopotential` field; `EarthOrography` smoothed vs
  unsmoothed differ; `set!` smooths by default for `EarthOrography` and `ManualOrography`,
  `smoothing = false` keeps the field exactly, stronger parameters dampen more.
- Re-ran the test files that use orography (implicit, geopotential, initial conditions, output, drag, …).

## Documentation changes

`docs/src/orography.md`: removed `surface_geopotential` from text and the custom orography example,
documented the smoothing keywords of `set!`.

## Known limitations

- `EarthOrography(smoothing = false)` now skips the spectral round trip entirely, so the grid
  orography is the interpolated field without spectral truncation (previously still truncated).
- Smoothing parameters unchanged; less smoothing in grid space is left for experimentation.

## Future work

Experiment with less (or no) smoothing now that grid orography no longer needs to match a
spectral surface geopotential.
