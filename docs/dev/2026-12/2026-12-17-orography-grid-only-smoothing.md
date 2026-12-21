# Orography in grid space only, grid-cell averaged, smoothed by default also with `set!`

> Status: **completed**. `surface_geopotential` removed from all orographies, `EarthOrography` grid-cell averaged, spectral smoothing on by default (also in `set!`).

Date of initial draft: 2026-12-17

Base revision: a75c5d9308cf89277d8ca99d4813c13cb9acc7ac

## Originating prompt

> Can you look at issue 1481? I just commented on this, can you implement my suggestions as a PR
> and link the issue? Don't change the smoothing for now, just make sure that orography experiences
> smoothing by default and also when using set! with the option to switch smoothing off for set!
> or alter it's parameters

## Revision log

> Can you amend this PR to use a grid-cell averaged orography only, no spectral smoothing, also not via set! ?

- After comparing orographies at T32/T64/T128 (posted on the PR): interpolation subsamples and
  hits or misses individual peaks; any spectral treatment of the steep coastlines rings
  (−300 to −480 m without smoothing). `EarthOrography` now uses `RingGrids.grid_cell_average!`
  instead of interpolation, and spectral smoothing is off by default (`EarthOrography`, `set!`),
  still available via `smoothing = true`.

> Okay, mean sea level pressure looks bad, definitely put spectral smoothing back in please.

- A 10-day T64 PrimitiveWet run without smoothing showed strong ringing in mean sea-level pressure
  (922 to 1103 hPa vs 937 to 1063 hPa on main), noise in vorticity and rain over steep orography;
  CI failed in `initial_conditions.jl` (hydrostatic surface pressure over the highest orography
  2% off, the spectral surface pressure cannot represent the unsmoothed peak). Spectral smoothing
  back on by default for `EarthOrography` and `set!`, on top of the grid-cell average.

> Can this be one named tuple called orography_smoothing with (enabled=true, power=1, strength=...) etc?
> Otherwise it's ambiguous where it's applied too. (review comment on set!)

- `set!(model; orography, orography_smoothing = (; enabled, power, strength, fraction))` replaces the
  four separate smoothing keywords; any subset of keys, the rest from `model.orography`, unknown keys error.

> you think the smoothing! function should also be more general? So also other fields could be smoothed?
> [...] I like your suggestion go for it!

- `smooth_orography!` replaced by the general `spectral_smoothing_grid!(field, spectral_transform;
  enabled, power, strength, fraction)` in `dynamics/spectral_smoothing.jl` for any grid field
  (any number of layers), only in SpeedyWeather (no SpeedyTransforms changes, no type piracy).
  `smoothing_parameters`/`orography_smoothing_parameters` now return these keyword names.

> [Rename EarthOrography's fields to match the set! keys] Do 1 please!

- `EarthOrography`'s fields `smoothing::Bool`, `smoothing_power`, `smoothing_strength`, `smoothing_fraction`
  replaced by one field `smoothing::NamedTuple` with the same keys as `orography_smoothing`, e.g.
  `EarthOrography(spectral_grid, smoothing = (enabled = false,))`; any subset of keys
  (`merge_smoothing_parameters`), unknown keys throw an `ArgumentError`.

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
- New `spectral_smoothing_grid!(field, spectral_transform; enabled, power, strength, fraction)`
  for any grid field, holding exactly the previous `EarthOrography` smoothing
  (spectral round trip + `spectral_smoothing!`); `EarthOrography.initialize!` and `set!` call it.
- New `smoothing_parameters(orog)`: the orography's own smoothing fields if present, otherwise
  `DEFAULT_SPECTRAL_SMOOTHING` (the `EarthOrography` defaults, smoothing on).
- `EarthOrography` averages the high-resolution orography onto the model's grid cells
  (`RingGrids.grid_cell_average!`, on CPU then moved to the architecture, like the land-sea mask).
- Spectral smoothing on by default for `EarthOrography` and `set!`; in `set!` switched off with
  `orography_smoothing = (enabled = false,)`, parameters overridable per call with the keys
  `power`, `strength`, `fraction` (`orography_smoothing_parameters`).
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

- Without smoothing (`smoothing = false`) the steep slopes make the spectral surface pressure ring.
- Smoothing parameters unchanged; less smoothing in grid space is left for experimentation.

## Future work

Experiment with less (or no) smoothing now that grid orography no longer needs to match a
spectral surface geopotential.
