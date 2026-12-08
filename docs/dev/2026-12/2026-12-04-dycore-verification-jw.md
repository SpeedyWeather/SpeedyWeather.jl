# Dynamical-core verification across backends: Jablonowski-Williamson baroclinic wave

> Status: **completed**. All planned runs are done and compared. CUDA.jl agrees with the CPU at the noise floor; Reactant GPU agrees at T64L8 but, at T256L24, has a persistent zonal-mean difference of 4-11 times the noise floor whose cause is open (see Results).

Date of initial draft: 2026-12-04

Base revision: e3b44baf8 (branch `mg/reactant-precision`)

## Originating prompt

> We want to add a benchmark script that checks for correct physical dynamics
>
> Set up a Jablonowski–Williamson wave test case
>
> Here's a hand off that describes it handoff.md
>
> In the end we want figures for the paper that show the wave on CPU, Reactant GPU and CUDA GPU

The handoff (`handoff.md`, 2026-12-04) is the plan this document follows. It covers two tests;
this document covers test 1, the Jablonowski-Williamson baroclinic wave. Test 2 (Held-Suarez) is
future work.

## Revision log

> 2026-12-04: `ConstantPressure` fails on Reactant (see Known limitations). The `reactant-gpu`
> variant therefore starts from the initial state computed on the CPU, the fallback the handoff
> gives for day-0 differences. CUDA computes its own initial state, as planned.
>
> 2026-12-04: The perturbation for the noise floor is additive in spectral space, normal, on all
> harmonics of degree 1 to the truncation, with a norm of 1e-7 of the vorticity's norm in every
> layer (the handoff only says "relative 1e-7").
>
> 2026-12-04: Results are stored as JSON metadata plus raw Float32 binaries instead of a format
> that needs a new dependency of the benchmark environment.
>
> 2026-12-04: Added to the comparison beyond the handoff: the global-mean surface-pressure
> difference over time (4th panel), e-folding times of the differences (days 3-9), run-to-run and
> thread-count reproducibility checks, and diagnostics of the Reactant difference at T256L24
> (strict Float32 runs, inversion accuracy of the implicit operator, decomposition by latitude,
> degree and order).
>
> 2026-12-04: User asked why snapshots are not taken with a callback and the regular `run!`. Written
> up for later as `handoff-snapshots.md` (repo root; `ArrayOutput` is the likely route). User also
> asked for `handoff-implicit-reactant.md` on rebuilding the implicit operators every time step on
> Reactant.
>
> 2026-12-04: The README also documents the transform round-trip scripts of a parallel session
> (`run_transform.jl`, `compare_transform.jl`, `transform_common.jl`, write-up
> `2026-12-04-transform-roundtrip-verification.md`), which share `variants.jl`.
>
> 2026-12-04: At the user's request the scripts moved from `SpeedyWeather/benchmark/verification/` to
> `SpeedyWeather/verification/`, with the shared files at its root and one directory per test
> (`jw/`, `transform/`). Results and figures are kept there too (ignored by git), and the two
> analysis scripts moved from the work directory to `jw/analysis/`. Figure labels are CPU, CUDA and
> Reactant GPU, without a figure title.
>
> 2026-12-04: Merged `origin/main` into the branch (`mg/verification`, merge 14ec6c93e), which brings
> #1460: `set!`, `ConstantPressure` and `ArrayOutput` work under Reactant. The scripts use it: every
> variant now computes its own initial state (no copy from the CPU), and `jw/run.jl` runs the regular
> `run!` with an `ArrayOutput` instead of its own time loop (`time_stepper` and the Reactant time
> stepper removed). Verified: on the merged code the new pipeline reproduces the old CPU results at
> T64L8 bitwise (reference and perturbed seed 1, all 16 snapshots). All runs were repeated with the
> new pipeline on the merged commit.
>
> 2026-12-08: The scripts were simplified to produce only the differences and maps figures
> (`docs/dev/2026-12/2026-12-08-simplify-jw-verification.md`). `jw_summary.md`, the CSV files,
> `jw_differences_surface_pressure`, `cases.jl`, `compare_runs.jl` and `jw/analysis/` are gone; the
> file names below describe the scripts as they were on 2026-12-04.

## Problem description

The GPU paper reports throughput only. A mock review asked for evidence that the optimised code
paths compute the right answer: a standard dynamical-core test on CPU, CUDA.jl and Reactant, with
differences relative to the CPU reference.

## Background

Bitwise agreement is not expected. The backends order floating-point operations differently
(different Fourier and Legendre transforms, kernel fusion by XLA), and the baroclinic wave is an
unstable flow in which rounding differences grow. A backend's difference from the CPU reference is
therefore only meaningful next to a noise floor: CPU runs whose initial vorticity is perturbed at
rounding level. A backend agrees if its difference stays within that envelope; a curve well above
it from the first days, with a different growth rate, or a drift in a global mean would be a
finding.

## Summary of changes

New directory `SpeedyWeather/verification/` (no model code changed). The files shared with the
transform round-trip tests are at its root, the Jablonowski-Williamson test is in `jw/`:

- `variants.jl`: the variant registry. `cpu` (CPU, default `SpectralTransform`), `cuda`
  (`GPU()`, default `SpectralTransform`: kernels, cuFFT with graphs, Legendre in bands from T128 on),
  `reactant-gpu` (`ReactantDevice()` on the GPU, default `SpectralTransform`: Legendre and DFT in
  bands, matrix products in full precision). The transform is always passed explicitly. Every
  entry has a `label` for the figures.
- `common.jl`: results file format, area weights, perturbation, metadata.
- `backends/reactant.jl`: Reactant methods of the transform round-trip scripts (none needed by `jw/`).
- `jw/cases.jl`: the case `jw` as in the handoff: `PrimitiveDryModel`, `ZonalWind`,
  `JablonowskiTemperature`, `ConstantPressure`, `ZonalRidge`, `dynamics_only = true`, default
  octahedral Gaussian grid, Float32, 15 days, daily snapshots of the logarithm of surface pressure
  and of the lowest layer's vorticity and temperature.
- `jw/run.jl`: one run per process (variant, resolution, seed): the regular `run!`, snapshots stored by
  an `ArrayOutput` and written to `<run>.json` and `<run>.bin`.
- `jw/compare_jw.jl`: tables (markdown, CSV) and figures from all runs found, no variant list.
- `jw/compare_runs.jl`: bitwise comparison of two runs.
- `jw/analysis/difference_structure.jl`, `jw/analysis/implicit_inversion_error.jl`: the diagnostics
  of the Reactant difference quoted under Results.
- `README.md`: usage, file format, measured cost, how to add a variant.

Results and figures are kept in `jw/results/` and `jw/figures/`, ignored by git. `jw/results/` holds
`jw_T64L8/` and `jw_T256L24/`, the reproducibility runs in `checks/rerun/` and `checks/threads6/`, and
the strict-Float32 Reactant runs in `diagnostics/strict_fp32/` with links to the CPU runs.
`jw/figures/` holds the figures, the diagnostic's in `diagnostics/strict_fp32/`. The SLURM job scripts
and logs are only in the work directory `/p/tmp/maxgelbr/code/claude_verification_2026-12-04/`
(`jobs/`, `logs/`), which also holds a copy of all results.

## Testing and verification

The results are from the final runs (SLURM jobs 3796413-3796424, 2026-12-04 evening) with the
merged code: Julia 1.12.2, CUDA.jl 6.4.1, Reactant 0.2.308 (Reactant_jll 0.0.443), H100 80GB, AMD
EPYC 9554 with 16 threads. The CPU runs started before the verification scripts were committed and
record commit 14ec6c93e (the merge, scripts untracked), the later runs dbdf82d91, which only adds the
scripts and write-ups. Apart from #1457 and #1460 (merged from main, see below), the dynamical
core and transforms are identical to the revisions the paper's CUDA (2026-12-01) and Reactant
(2026-12-02) benchmarks ran from: only output writers and the zenith angle changed, neither used
here.

- **Identical time stepping**: Δt = 1200 s (T64L8) and 300 s (T256L24), 1 spin-up step then 72 or
  288 steps per day, 1081 and 4321 steps in total for every run. `compare_jw.jl` checks Δt, the
  spin-up, the steps per snapshot, the start time and the step count of every snapshot against
  the reference; `run.jl` checks the number of stored snapshots and the clock after the run.
- **The merge and the new pipeline change nothing on CPU and CUDA**: the CPU reference and its 3
  perturbed runs at T64L8 and T256L24, and the CUDA runs at both resolutions, are bitwise identical in
  all 16 snapshots to the first runs (commit e3b44baf8, the custom time loop of the first version).
  Reactant differs from its first runs by design: it now computes its own initial state, and
  `run!` compiles its time steps differently.
- **Reproducibility** (first pipeline, T64L8, 15 days, `compare_runs.jl`): a rerun of `cpu` (another
  job), `cpu` with 16 against 6 threads, a rerun of `cuda` and a rerun of `reactant-gpu` are each
  bitwise identical to the original in all 16 snapshots. So the CPU reference and both GPU paths
  are deterministic, and the noise floor is not polluted by run-to-run noise.
- **Smoke tests** of every script at T64L8 on the login node's A40, and of the moved scripts in
  `SpeedyWeather/verification/`.

## Results

Figures and tables are in `SpeedyWeather/verification/jw/figures/`:

- `jw_differences_surface_pressure.{pdf,png}`: the paper figure asked for by the handoff, the
  area-weighted rms surface-pressure difference to the CPU against time (log axis), both
  resolutions, one line per variant, the perturbed CPU runs as a shaded envelope.
- `jw_T64L8_maps_day9.{pdf,png}`, `jw_T256L24_maps_day9.{pdf,png}`: the wave at day 9 on each
  backend (surface pressure, lowest-layer vorticity) and the surface-pressure difference to the CPU.
- `jw_T64L8_differences.*`, `jw_T256L24_differences.*`: all three fields and the global-mean
  surface pressure; `jw_summary.md` and the CSV files: all numbers.

### Variants

Ran: `cpu` (reference, plus 3 seeds of the perturbed initial state), `cuda`, `reactant-gpu`, each at
T64L8 and T256L24, 15 days. Resolved transforms: CPU without bands; CUDA 0 Legendre bands at T64,
4 at T256 (cuFFT with graphs); Reactant 1 Legendre and 1 DFT band at T64, 4 and 4 at T256, all with
`full_precision = true`. Not run, as the handoff said: Reactant on the CPU and the dense matrix
transform (`reactant-cpu` and `cuda-matrix` are in the registry, unrun). Held-Suarez (test 2) not
started.

### The wave

Measured: the wave develops on all backends as in the reference. At day 9 the minimum surface
pressure is 938.67 hPa at T64L8 on all three, and 941.37 hPa at T256L24 on the CPU and 941.38 hPa on
CUDA and Reactant. The day-9 maps of the three backends are indistinguishable by eye.
Their differences (about 1e-2 hPa) are four orders of magnitude below the wave's amplitude.

### Day 0

Measured: rounding level. Every variant computes its own initial state.

- **Surface pressure** (l2/max): 2.9e-4/3.8e-3 hPa at T64L8 on both GPU variants; 1.0e-3/1.1e-2 hPa
  (CUDA) and 8.3e-4/7.6e-3 hPa (Reactant) at T256L24. These come from the transform of the constant
  initial pressure: the grid log surface pressure is constant to the last bit on Reactant (both
  resolutions) and CUDA at T64L8, but varies by 8 (T64L8) and 15 ulp (T256L24) on the CPU and 16 ulp
  on CUDA at T256L24.
- **Vorticity**: 1.2e-12 s⁻¹ (CUDA, T64L8) to 3.5e-12 s⁻¹ (Reactant, T256L24).
- **Temperature**: CUDA 6.3e-5 K (T64L8) and 7.1e-5 K (T256L24); Reactant 1.9e-4 K and 5.4e-4 K (max
  1.6e-3 K, 2e-6 relative). Reactant's initial temperature differs more than CUDA's. That is
  consistent with Reactant's larger transform error for fields with a large mean (measured by the
  transform verification, see below). In the first runs Reactant started from the CPU's initial
  state (day-0 temperature 8e-6 and 2.6e-5 K), and its later ratios to the noise floor were nearly
  the same (T256L24 vorticity 10.7/5.6/3.6 at days 5/7/9 against 11.3/5.8/4.1 now). So the initial
  state is not what drives the later differences.

### Differences to the CPU, ratio to the mean of the noise floor

l2 = area-weighted rms difference; noise floor = the 3 perturbed CPU runs (min-max); ratio = l2 / the
noise floor's mean.

| | | day 5 | day 7 | day 9 |
|---|---|---|---|---|
| T64L8 surface pressure [hPa] | noise floor | 8.9e-4–1.2e-3 | 1.0e-3–1.1e-3 | 1.4e-3–1.5e-3 |
| | cuda | 1.29e-3 (1.23) | 1.39e-3 (1.32) | 1.69e-3 (1.19) |
| | reactant-gpu | 1.79e-3 (1.71) | 1.92e-3 (1.82) | 2.76e-3 (1.95) |
| T256L24 surface pressure [hPa] | noise floor | 1.10e-3–1.11e-3 | 1.28e-3–1.34e-3 | 1.63e-3–1.75e-3 |
| | cuda | 1.72e-3 (1.55) | 1.92e-3 (1.45) | 2.20e-3 (1.30) |
| | reactant-gpu | 2.96e-3 (2.68) | 3.16e-3 (2.40) | 3.97e-3 (2.35) |

Ratios of the other fields at days 5/7/9:

| | T64L8 vorticity | T64L8 temperature | T256L24 vorticity | T256L24 temperature |
|---|---|---|---|---|
| cuda | 1.03 / 1.07 / 1.18 | 1.06 / 1.12 / 1.14 | 1.38 / 1.43 / 1.80 | 1.62 / 1.94 / 2.08 |
| reactant-gpu | 1.86 / 1.86 / 1.91 | 2.13 / 2.00 / 2.10 | 11.28 / 5.77 / 4.10 | 6.80 / 5.22 / 4.84 |

e-folding times of the differences over days 3-9 (vorticity / temperature): noise floor 2.0-2.1 /
2.0-2.2 days (T64L8) and 2.9 / 2.5-2.6 days (T256L24); cuda 2.0 / 2.0 and 2.5 / 2.2; reactant-gpu
2.1 / 2.1 and 11.9 / 3.4. Surface pressure hardly grows before day 9 (fits of 10-23 days in all runs).

Global-mean surface pressure (mass check): it rises by 0.048 hPa (T64L8) and 0.060 hPa (T256L24)
over 15 days in every run, the CPU reference included, so that is the model's own behaviour
(the prognostic variable is the logarithm of surface pressure). The largest difference to the
reference over days 0-9 is 0.9-1.6e-4 hPa for the perturbed CPU runs, 0.9-1.3e-4 hPa for CUDA and
2.7-4.1e-4 hPa for Reactant (4e-7 relative). No drift.

### Reading of the numbers

Measured:

- **CUDA.jl** stays within or just above the noise floor (ratio 1.0-1.3 at T64L8, 1.3-2.1 at
  T256L24). Its differences grow at the noise floor's rate.
- **Reactant at T64L8** sits at a constant 1.7-2.1 times the noise floor in all three fields, with
  the same growth rate: a larger per-step rounding difference than CUDA's, nothing systematic.
- **Reactant at T256L24** has a difference that appears within the first day and then hardly
  grows. Lowest-layer vorticity is 3.0e-8 s⁻¹ at day 1, against 1.4e-9 for the noise floor and
  2.2e-9 for CUDA (field rms 2.3e-6). As chaotic growth of the noise floor catches up, the ratio
  falls from 11.3 (day 5) to 4.1 (day 9). The difference is zonally symmetric: power by zonal order
  m = 0 is 100 % (vorticity) and 99 % (temperature) of the difference at day 1 and 94 % (vorticity)
  at day 5, against 65-77 % for the noise floor and CUDA. It is largest in the tropics at day 1
  (vorticity 3.7e-8 s⁻¹ at |latitude| < 30°, `jw/analysis/difference_structure.jl`). The first runs
  (initial state from the CPU, custom compiled time loop) showed the same: 100 %/97 % zonal mean,
  ratios 10.7 to 3.6. By degree it sits at 32-127, where the noise floor sits
  at 128-191. In the day-9 map of the surface-pressure difference, bands along latitude circles
  dominate.
- **Ruled out by measurement**:
  - TF32 in matrix products outside the transform. A Reactant run with `NVIDIA_TF32_OVERRIDE=0`
    and `--xla_gpu_enable_triton_gemm=false` (first pipeline, `results/diagnostics/strict_fp32/`)
    gives the same ratios as the default at both resolutions (T256L24 vorticity 10.33/5.37/3.53
    against 10.66/5.56/3.56). It differs bitwise from the default run,
    while two default runs are identical, so these settings change the compiled program, but not
    the agreement.
  - The accuracy of the implicit operator's inverse. Reactant inverts with Gauss-Jordan without
    pivoting, the CPU with pivoted LU. Both are accurate to 2-3e-7 relative to the Float64 inverse
    at T64/T256 with 8/24 layers, as cond(S) ≈ 20 (`jw/analysis/implicit_inversion_error.jl`).
  - The transform on zero-mean input. The parallel transform verification measured Reactant's
    one-way differences to the CPU at 2-11 ulp at all truncations up to T1024, without a band-edge
    signature.

- **Not the zonal mean of a single transform either.** Measured by the parallel transform
  verification on request (`probes/zonal_input_probe.{jl,log}` in
  `/p/tmp/maxgelbr/code/claude_transform_2026-12-04/`). It used one-way errors against a Float64
  CPU transform at T256 for a temperature-like input (250 K plus a zonal profile plus eddies) and a
  vorticity-like input (zonal jet plus eddies). Reactant's error in the zonal mean (m = 0) is 1.0
  (spectral→grid) and 1.3 times (grid→spectral) the CPU's. Its extra error is in the eddies
  (m > 0): 3.5-3.8 and 2.0-2.4 times the CPU's, as the large zonal mean leaks into the eddies more
  than on the CPU. CUDA is 0.88-1.14 times the CPU everywhere. My earlier hypothesis, rounding of
  the m = 0 Fourier coefficient for fields with a large mean, is therefore not supported.

Open: what turns Reactant's per-step differences into a zonal-mean difference at T256L24. Not
tested: the eddy errors could feed back into the zonal mean through the nonlinear terms, or
another reduction in the time step (e.g. the implicit operators rebuilt every step in traced code)
could differ. Cheap next tests: (1) T256L24 runs of Reactant with `dft_bands = 1` and/or
`legendre_bands = 1`, two registry entries, about 15 GPU minutes each; (2) snapshots within the
first day (hourly) for CPU, CUDA and Reactant, to see whether the offset appears in the first
steps (the leapfrog start) or accumulates over the day.

In absolute terms all differences remain far below anything physically visible. The surface-pressure
difference is at most 4.0e-3 hPa rms at day 9 at T256L24, and the maps are indistinguishable. By the
handoff's criterion, though, Reactant at T256L24 is a finding: from the first day it is well above the
noise floor and grows at a different rate.

## Documentation changes

`SpeedyWeather/verification/README.md`. The documentation pages are unchanged.

## Known limitations

- The cause of Reactant's zonal-mean difference at T256L24 is not established (see Results).
- The noise floor has 3 members; their spread is narrow (max/min below 1.1 from day 2 on), so the
  envelope is well defined, but more members would give a better estimate of its spread.
- Only the lowest layer is compared for vorticity and temperature.
- `ConstantPressure` failed on Reactant (`set!` of a number into the 1D spectral surface pressure
  indexed a traced array element by element). Fixed upstream in #1460, merged into this branch; the
  verification no longer needs a workaround.
- The perturbation of the noise floor (`perturb_vorticity!`) is only exercised on the CPU; on other
  architectures it relies on `copyto!` into the device array and checks the result.

## Future work

- The two tests of the Reactant zonal-mean difference above (band settings, sub-daily snapshots).
- Test 2 of the handoff: Held-Suarez at T64L24 over 1200 days.
- Snapshots with the regular `run!` (`handoff-snapshots.md`) and the implicit operators on
  Reactant (`handoff-implicit-reactant.md`).
- Further variants, one registry entry each: Reactant on the CPU, the dense matrix transform,
  AMD and Apple GPUs, other band settings.
