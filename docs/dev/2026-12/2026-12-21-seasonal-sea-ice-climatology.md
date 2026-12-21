# Prescribed sea-ice concentration from a monthly climatology: `SeasonalSeaIceClimatology`

> Status: **completed**. Implemented with the concentration prescribed only (option 1) in PR #1495, tests pass on the CPU, Metal and Reactant (CPU backend).

Date of initial draft: 2026-12-21

Base revision: 22d9ba887 (`origin/main`)

## Originating prompt

> execute the handoff

The hand-off (`handoff.md`, 2026-12-21, written after PR #1494 was abandoned) served as the plan. It asked the user to
choose how the prescribed ice exchanges energy with an interactive ocean. The user asked to execute it, so its
suggested option 1 is used (see below).

## Revision log

- Option 1 of the hand-off: only the concentration is prescribed, with no exchange with the ocean.
- Cherry-picked the `get_step` change of #1406 (dc7ab0143). Without it, a sea ice without a step dimension
  (`PrescribedSeaIce`, the new climatology) does not compile on Metal in the surface roughness.

> We don't want to test exact values. Just test that North summer < North winter; North summer < south summer;
> South summer > South winter; ...

- The ice areas are no longer compared with the file's table. Instead the tests check the seasonal cycle: in March
  (north winter, south summer) vs September (north summer, south winter), summer < winter within each hemisphere,
  and in the same month the summer hemisphere has less ice than the winter hemisphere.
- The Reactant test compiles only the sea ice time step. Compiling `run!` of the whole PrimitiveDry model with the
  climatology passed locally but took 5.4 min, too long for the unit group.

## Problem description

The only sea ice that gives realistic concentrations is `ThermodynamicSeaIce`, which is prognostic and depends on the
simulated SST. There is no observed counterpart: an ice that follows a climatology, as `SeasonalOceanClimatology` does
for the SST. SpeedyWeatherAssets has had a monthly climatology, `data/boundary_conditions/sea_ice.nc`, since v1.1.0
(= `DEFAULT_ASSETS_VERSION`).

## Background

- `sea_ice.nc`: variable `sic` (units "1"), 96 × 48 full Gaussian grid × 12 months, the same grid, months and land
  mask as `sea_surface_temperature.nc`; NaN where the file has no data.
- `SeasonalOceanClimatology` (`parameterizations/ocean.jl`) reads the SST with `get_asset`, interpolates it onto the
  model grid with `RingGrids.interpolate_ignoring_nan!` in `initialize!`, and interpolates linearly in time on every
  time step with `monthly_interpolation` and `interpolate_monthly_climatology_kernel!`. Both are branch-free and
  work on Reactant.
- The concentration is declared by `variables(::AbstractSeaIce)` as `GridXY()` without a step dimension, as for
  `PrescribedSeaIce`. Its readers are the ocean albedo, the insulation of the sensible and humidity fluxes, the surface
  roughness and the output.

## Summary of changes

- `SeasonalSeaIceClimatology <: AbstractPrescribedSeaIce` in `parameterizations/sea_ice.jl`. Its fields `grid`,
  `file = "sea_ice.nc"`, `path`, `from_assets`, `version`, `varname = "sic"` and `FieldType = FullGaussianField`, and
  the derived `monthly_concentration` (12 layers), mirror the SST climatology.
- `initialize!(sea_ice, model)`: read and interpolate as the SST climatology does. Then NaN → 0 (points with no ice
  data nearby), 0 over land (`mask!(…, :land; masked_value = 0)`), and clamp to [0, 1].
- `initialize!(vars, sea_ice, model)` is one `timestep!`. `timestep!` interpolates in time with the SST kernel and
  then clamps to [0, 1]. Linear interpolation in Float32 can round to one ulp above 1.
- No `filter!` method: the no-op fallback applies.
- `get_step(::AbstractVector, step)` returns the vector itself (cherry-picked from #1406).

### Energy with an interactive ocean: option 1

The concentration is forcing. Freezing and melting do not exchange latent heat with the ocean, and the SST under ice
is not constrained. With a prescribed SST (`SeasonalOceanClimatology`) there is no difference. With `SlabOcean`,
energy is conserved over a year because the climatology is periodic, but the seasonal latent heat is not exchanged
and the SST under ice can drop below freezing. This caveat is documented in the docstring and in `docs/src/sea_ice.md`.

## Testing and verification

- `test/parameterizations/ocean_sea_ice.jl`: the new type in the ocean × sea ice loop; a testset for the
  initialization (in [0, 1], 0 over land, finite, equal to the monthly field at weight 0 and between the two months
  otherwise, Float32 and Float64); short runs with `SlabOcean` and `SeasonalOceanClimatology`; the seasonal cycle
  of the NH/SH ice areas (relations between March and September, no values).
- `test/dynamics/get_step.jl` from #1406.
- `test/GPU/sea_ice.jl`: after initialization and after one time step the concentration matches the CPU's.
- `test/reactant/test_sea_ice.jl`: on Reactant, the monthly fields interpolated in `initialize!` and the time
  interpolation compiled with a traced clock (`@jit timestep!`) both match the CPU's.

Results on 2026-12-21 (Apple M3):

- `get_step.jl` 3/3; `ocean_sea_ice.jl` passes with `--check-bounds=yes`. The ocean × sea ice loop is 150/150 in
  10.4 min (5 more combinations than before). The climatology testset is 34/34 in 3.3 min.
- The GPU test on Metal is 5/5, without `--check-bounds` because the disk is nearly full.
- The Reactant test is 4/4 in 2.4 min with Julia 1.11 on Reactant's CPU backend. The full model, compiled with
  `run!(simulation, steps = 2)`, matched the CPU and stayed finite (6/6), but is not part of the test.
- On the T32 model grid, the ice areas per hemisphere are within 5 % of those of the file's grid for every month.

## Documentation changes

- A section "Sea ice climatology" in `docs/src/sea_ice.md`, with a cross-link in `docs/src/ocean.md`.
- A CHANGELOG line. Only `SpeedyWeather/` changes, and it is already at 0.27.0-DEV.

## Known limitations

- No heat exchange with a `SlabOcean` (see above).
- Ocean points with no data nearby in the file, such as the Ross and Weddell ice shelves, get no ice (0).
- The NH maximum ice area of the file is ≈ 30 % above the observed area, because coastal cells count as all ocean on
  the 96 × 48 grid.

## Future work

- Option 2: exchange the latent heat of the prescribed changes with a `SlabOcean` (`SST += Δℵ/freeze_rate`).
- A joint tuning of the radiation with prescribed and with thermodynamic sea ice.
