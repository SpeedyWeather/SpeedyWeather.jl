# Handoff: Reactant time loop needs GPU memory proportional to the number of steps (VegetationClimatology)

> Status: **fixed locally, uncommitted** (2026-12-09). Option 1 done, option 3 only drafted (pass not excluded,
> upstream issue not posted), see "Resolution" at the end; the 100-year run on the H100 is still to do.

Date: 2026-12-09. Found on branch `mg/reactant-precision` (PR #1450), revision `b8362b037` (code identical to
`1093dc40f` for everything below), Reactant v0.2.311, Julia 1.12.2, NVIDIA H100 80GB.

## Goal

A compiled Reactant time loop (`SpeedyWeather.time_steps!(simulation, n)`) should need the same GPU memory for
any number of steps `n`. Right now, with the default `PrimitiveWetModel`, it needs 50,688 extra bytes per time step at T32
(four Float32 grid fields). Long runs without output therefore run out of GPU memory.

Done means: the compiled memory of `time_steps!` doesn't grow with `n` (check as under "Reproduce"), unit tests
and the Reactant tests pass, and the 100-year period of `SpeedyWeather/benchmark/long_integration.jl` runs on the H100.

## Symptom

`long_integration.jl` (T32L8, PrimitiveWet, Reactant on the H100, no output) ran 10, 20, …, 90 simulated years
without problems, at 29–30k SYPD. The 100-year period (1,314,001 steps) failed when the compiled program was run:

```
W hlo_rematerialization.cc:3932] Can't reduce memory use below 60.17GiB (64612428648 bytes) by rematerialization;
  only reduced to 62.05GiB (66631347004 bytes)
ERROR: LoadError: RESOURCE_EXHAUSTED: Out of memory while trying to allocate 62.05GiB with allocator GPU_0_bfc
  on device 0. [executable_name='reactant_time_st...']
```

XLA's default limit on the H100 is 59.4 GiB (Reactant's `XLA_REACTANT_GPU_MEM_FRACTION` defaults to 0.75). The
90-year program needed about 55.8 GiB at the same rate and still fit. Job log:
`/p/tmp/maxgelbr/code/Speedy2/claude_long_integration_2026-12-08/long-integration-3893011.log`.

## Cause

In every time step, `VegetationClimatology` copies its four constant fields from the model into the variables
(`SpeedyWeather/src/parameterizations/land/vegetation.jl`, `soil_moisture_availability!`, lines 232–236):

```julia
high_vegetation_cover .= vegetation.high_vegetation_cover
low_vegetation_cover .= vegetation.low_vegetation_cover
high_vegetation_leaf_area .= vegetation.high_vegetation_leaf_area
low_vegetation_leaf_area .= vegetation.low_vegetation_leaf_area
```

The land surface roughness (`surface_roughness!` for `LearnedLandRoughness`, `surface_fluxes/surface_roughness.jl`)
reads these variables in `parameterization_tendencies!`, *before* `land_timestep!` copies them in the same step
(order in `time_step!`, `time_stepping/time_integration.jl` lines 119–123). In the traced loop each of the four is
therefore a loop-carried value: in step 0 it is the value the variables had on entry, in every later step it is the
model's field, which is loop-invariant.

Reactant's optimization turns each of these into a table with one row per time step, built before the
`stablehlo.while` and read with `dynamic_slice` at the step index. From the optimized StableHLO for `n = 1237`:

```mlir
%35 = stablehlo.reshape %arg93 : (tensor<3168xf32>) -> tensor<1x3168xf32>
%36 = stablehlo.broadcast_in_dim %arg162, dims = [1] : (tensor<3168xf32>) -> tensor<1236x3168xf32>
%37 = stablehlo.concatenate %35, %36, dim = 0 : (tensor<1x3168xf32>, tensor<1236x3168xf32>) -> tensor<1237x3168xf32>
...
// inside the while body
%1045 = stablehlo.dynamic_slice %37, %iterArg, %c_589, sizes = [1, 3168] : (tensor<1237x3168xf32>, ...) -> tensor<1x3168xf32>
```

The arguments, mapped to Julia via the trace paths of `Reactant.Compiler.compile_mlir`:

| Argument | Variable |
|---|---|
| `%arg93`–`%arg96` | `variables.parameterizations.land.{high,low}_vegetation_cover`, `{high,low}_vegetation_leaf_area` |
| `%arg162`–`%arg165` | `model.land.vegetation.{high,low}_vegetation_cover`, `{high,low}_vegetation_leaf_area` |

There are four such tables (`tensor<1237x3168xf32>`) and no other tensor sized by `n`. Four fields × 3168 grid
points × 4 bytes = 50,688 bytes, exactly the measured growth per step. A `select(step == 0, initial, invariant)`
would need constant memory. The table is also redundant in practice: `initialize!(model)` already runs the
vegetation's `timestep!` once (via `initialize!(vars, model.land, model)` in `dynamics/initial_conditions.jl`),
so both values are equal on entry. The compiler can't know that.

## Why it matters beyond the benchmark

Without output, the Reactant `run!` compiles the whole run as one `time_steps!(simulation, n_steps)`
(`SpeedyWeather/ext/SpeedyWeatherReactantExt.jl`, `time_stepping!`). So `run!(simulation, period = Year(100))` on
Reactant fails the same way. With output, it compiles one program per output interval, so memory is bounded by the
output interval.

Estimates from the per-step growth, not measured beyond T32:

| | T32 | T64 |
|---|---|---|
| Grid points | 3,168 | 10,944 |
| Δt | 2400 s | 1200 s |
| Extra memory per simulated year | 0.62 GiB | 4.3 GiB |
| Longest run without output in 59.4 GiB | ≈ 95 y | ≈ 14 y |

The tables are filled at the start of every run and read once per step. SYPD doesn't depend on the period (10–90 y
within ±2 %), so this is a memory problem, not a speed one.

## Reproduce

Scripts in `/p/tmp/maxgelbr/code/Speedy2/claude_long_integration_2026-12-08/`. They need a GPU (`using CUDA`
first, as in the Reactant tests). The login02 A40 is enough since nothing is run, only compiled. Use the benchmark
environment of the frozen worktree, or any environment with Reactant ≥ 0.2.305 and CUDA:

```bash
/p/system/packages_rhel9/tools/julia/1.12.2/bin/julia \
    --project=/p/tmp/maxgelbr/code/Speedy2/wt_long_integration/SpeedyWeather/benchmark memory_vs_steps.jl
```

- `memory_vs_steps.jl` compiles `time_steps!` for `n = 1237` and `n = 2474` and prints the compiled memory stats
  (`ifrt_loaded_executable_get_compiled_memory_stats` / `PjRtLoadedExecutableGetCompiledMemoryStats`, no run).
  It also writes the optimized StableHLO to `time_steps_<n>.mlir`. Result on 2026-12-08:
  `temp 83,112,840 B` (n = 1237) and `temp 145,813,384 B` (n = 2474), a difference of 50,688 B × 1237.
  After a fix the two `temp` values should be equal.
- `grep -o "tensor<1237x[^>]*>" time_steps_1237.mlir | sort | uniq -c` lists the tables (`\b` before the
  number doesn't match, the `x` is a word character).
- `argument_paths.jl` prints the trace paths of given `%argN`, and `resolve_cpu.jl` turns them into field names on a
  CPU model. Resolving them on the Reactant variables fails because a `Field` is an `AbstractArray`.

## Fix options

1. **Copy the vegetation fields only once, in `initialize!(vars, ::VegetationClimatology, model)`**, and leave
   only the soil moisture availability in `timestep!`. There is a precedent: `soil_moisture_capacity` is copied
   from the model only in the `initialize!` of `SeasonalSoilMoisture` and `LandBucketMoisture` (`soil_moisture.jl`
   lines 126 and 237). The variables are then never written in the loop, so they aren't loop-carried. Questions
   to settle:
   - A change to `model.land.vegetation.*` after `initialize!(model)` no longer reaches the variables, because
     `initialize!(simulation)` (called by every `run!`) doesn't reinitialize the land variables. Check whether
     the docs (`docs/src/land.md`, `surface_fluxes.md`, `albedo.md`) show such use.
   - For differentiation, a gradient with respect to `model.land.vegetation.*` would then flow only through the
     initialization. Nothing in `test/differentiability` differentiates with respect to vegetation as far as I
     could see.
2. **Read the model fields directly** in the surface roughness and the soil moisture availability, and drop the
   four `ParameterizationVariable`s (or keep them only for output). This changes the interface between components.
   Look for any other reader first (`grep -rn vegetation_cover SpeedyWeather/src`).
3. **Upstream (Enzyme-JAX, through Reactant):** the rewrite of "carried value = invariant after step 0" into an
   `n`-row table is the actual problem; any component with the same pattern would hit it. A minimal Reactant
   reproducer is a `@trace for` loop that first reads a carried array and then overwrites it with a loop-invariant
   array. I haven't identified which pass does it. Disabling passes one by one in `reactant_compile_options`
   (`REACTANT_EXCLUDED_PASSES` in `SpeedyWeatherInternals/src/Utils/utility_functions.jl`) is one way to find it.

Option 1 or 2 fixes this instance; option 3 fixes the class. Fix 1 or 2 and also report 3.

The same pattern could appear in other configurations, e.g. other land, ocean or albedo components that copy a constant model
field into the variables every step. In the default `PrimitiveWetModel` there is none besides these four, since
the growth is exactly four fields.

## Workarounds until then

- `XLA_REACTANT_GPU_MEM_FRACTION=0.9` (about 71.7 GiB on the H100) lets the 100-year T32 run fit. Not tested.
- Run with output (bounded by the output interval), or call a compiled `time_steps!` for a shorter chunk repeatedly.

## Follow-ups

- The 100-year point of `long_integration.jl` is missing. Results for the reference run and 10–90 years, and the
  figure without 100 years, are in `SpeedyWeather/benchmark/assets/long_integration/` (untracked).
  After the fix, rerun everything or only the 100-year period (about 40 min on the H100).
- Per `CLAUDE.md`: unit test for the change, CHANGELOG line, version bump of `SpeedyWeather` (`+DEV`).
  A behaviour change like option 2 may need an implementation plan first.
- A regression test could compile `time_steps!` for two small `n` on Reactant and compare the compiled temp memory.
  It would only run where the memory stats are available, which includes the CPU backend.

## Not verified

- Which Enzyme-JAX or XLA pass builds the tables.
- That option 1 removes all four tables, and that SYPD is unchanged with it. Expected, not tested.
- The T64 numbers above (extrapolated from the per-step growth at T32).
- Whether the CPU Reactant backend shows the same tables. The StableHLO is produced before the backend-specific
  XLA compilation, so it most likely does.

## Resolution (2026-12-09, on `mg/fix-reactant-memory-leak` from `c790e1e6`)

Mechanism, from a 10-line Reactant reproducer (`2026-12-09-reactant-issue-draft-while-batch-fission.md`):
`while_simplify` makes the model's fields loop invariants, `while_licm` drops the carried variable and reads
`select(step == 1, initial, invariant)` (constant memory), then `greedy_while_loop_batch_fission` hoists that
`select` out of the loop by evaluating it for every step: the table. Excluding any one of the three removes it.

Changes:

- `VegetationClimatology` copies its four fields into the variables only in `initialize!(vars, …)` (option 1).
- `greedy_while_loop_batch_fission` is not excluded (decided 2026-12-09), only a comment next to
  `REACTANT_EXCLUDED_PASSES` (SpeedyWeatherInternals `1.1.0+DEV`) describes it as the candidate if the memory
  of a time loop grows again. The upstream issue is drafted, not posted.
- Tests: CPU `test/parameterizations/land.jl` (variables set at `initialize!`, not by the time step),
  Reactant `test_time_loop_memory.jl` (no tensor sized by `n` in the time loop of all four models,
  correctness group).

Verified on the Reactant CPU backend (macOS, Reactant v0.2.309), PrimitiveWet T32L8:

- Before: compiled temp memory 22,421,600 B (n = 37) and 24,297,056 B (n = 74), 50,688 B per step as on the H100.
- After: 20,799,744 B for both.
- With the vegetation fix, the time loop and the single time step compile to identical programs with and
  without excluding the pattern.
- The reverse-mode loop (Barotropic, 6 steps) still has extra per-step tables from the same pattern (a
  `[true, false, …]` mask, a `6×560×2` table), which excluding it removes (gradients still matched Enzyme on
  the CPU then, 12/12). Not a concern for the forward time loop, but memory of reverse-mode loops is larger
  than necessary.

Not verified: the 100-year run of `long_integration.jl` on the H100, SYPD on GPU, the full Reactant test
groups (only the new tests, the Barotropic loop gradients and the land tests were run).
