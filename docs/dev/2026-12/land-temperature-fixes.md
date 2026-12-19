# Fix ConstantLandTemperature NaNs and 3D function `set!` on soil layers

> Status: **completed**. Both bugs fixed and tested.

Date of initial draft: 2026-12-18

Base revision: 0dba778f

## Originating prompt

> Are the ConstantLandTemperature and set! with soil temperature now still an issue?
> Yes can you open a PR in SpeedyWeather to fix both those things please!

## Revision log

- Initial draft.

## Problem description

Both found while updating RainMaker.jl to v0.26 (SpeedyWeather/RainMaker.jl#75), reproduced on main:

1. `PrimitiveWetModel(spectral_grid; land = LandModel(spectral_grid; temperature = ConstantLandTemperature(spectral_grid)))`
   reports "NaN or Inf detected at time step 1". With its default `mask = true`, `ConstantLandTemperature`
   calls `mask!(soil_temperature, land_sea_mask, :ocean)`, whose default `masked_value` is NaN. The NaN
   ocean points enter the surface fluxes (land fraction 0 times NaN is still NaN) and from there the atmosphere.
2. `set!(simulation, soil_temperature = (λ, φ, k) -> ..., namespace = :land)` throws a `DimensionMismatch`:
   the 3D function `set!` always uses the atmospheric `σ_levels_full` (`nlayers` levels) as third
   coordinate, also for fields with a different number of layers (2 soil layers, ocean layers, ...).

## Background

`SeasonalLandTemperature` already masks ocean points with a fallback `ocean_temperature` (285 K), not NaN.

## Summary of changes

1. `ConstantLandTemperature` gets an `ocean_temperature` option (default 285 K) used as `masked_value`,
   consistent with `SeasonalLandTemperature`.
2. 3D function `set!`: if the field has as many layers as `σ_levels_full` the function gets σ as before,
   otherwise it gets the layer index `k = 1, ..., nlayers` (e.g. soil layer 1 is the top layer). Documented
   in the `set!` docstring.

## Testing and verification

- `ConstantLandTemperature`: no NaNs in the soil temperature after initialization, model runs a day
  without NaNs.
- `set!` of `soil_temperature` with a function `(λ, φ, k)` sets layer `k` as expected.

## Documentation changes

`set!` docstring.

## Known limitations

A non-atmospheric field that happens to have exactly `nlayers` layers still gets σ.

## Future work

Pass soil depth instead of the index, if a land geometry is made available to `set!`.
