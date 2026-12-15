# Spectral transform round-trip errors across backends

> Status: **completed**. All cases ran with dealiasing 3 and a Float64 CPU reference (T32–T1024, K = 1 and 73, three seeds, CPU, CUDA, Reactant GPU on an H100); a first run with the model's dealiasing 2 is kept below. A probe with zonal-mean-dominated inputs was added after a lead from the JW verification.

Date of initial draft: 2026-12-04

Base revision: e3b44baf8530a1cf548a2c090e4bbfef7433f7db (branch `mg/reactant-precision`)

## Originating prompt

> we want to start this work on the transform round trip across backends

The handoff `handoff-identity.md` (repository root, 2026-12-04) is the plan this document follows. It
comes from a mock review of the GPU paper that asked for "round-trip errors of every transform variant on
every backend, as a function of truncation up to the highest resolution claimed, in single precision".
It is the companion of `handoff.md` (whole-model tests, see `2026-12-04-dycore-verification-jw.md`),
whose variant registry is reused here.

## Revision log

> 2026-12-04: On Reactant the two directions are compiled as two separate programs and the round trip
> calls them one after the other. The one-way differences need each direction on its own, and a single
> round-trip program would only differ by fusion across the two directions.
>
> 2026-12-04, first run (dealiasing 2, the model default, as planned): the CPU round-trip error, the
> planned yardstick, grows from T86 on to 1.1e-3 at T1024, the same in Float64. The octahedral grid
> with dealiasing 2 does not invert exactly at the highest degrees. A round trip over the degrees
> l < 0.8 T was added as a rounding-level yardstick (still in the summary table).
>
> 2026-12-04, user: "yes, add the Float64 CPU reference. Do all these tests with dealiasing = 3 (also
> the one already ran, redo them with dealising = 3)". Added `--dealiasing` (default 3) and a Float64
> CPU reference in every process: every backend's and the Float32 CPU's output against the CPU
> transform in Float64 of the same input, in both directions, as a third diagnostic group (third panel
> of the figure, third row of the breakdowns). All cases rerun with dealiasing 3; they are the main
> results below. The dealiasing-2 results are kept as the first run. This deviates from the handoff,
> which asked for the default dealiasing and no Float64.
>
> 2026-12-04: The JW verification found Reactant's difference to the CPU in the JW wave to be almost
> purely zonal mean (m = 0). The random inputs here have no large mean or zonal component, so a probe
> with temperature- and vorticity-like inputs was added (`probes/zonal_input_probe.jl`, not part of the
> registry-based scripts).
>
> 2026-12-04: At the user's request the JW work moved the verification scripts from
> `SpeedyWeather/benchmark/verification/` to `SpeedyWeather/verification/` (shared files at its root,
> the transform scripts in `transform/`). Only paths changed in the transform scripts, and the results
> files now go directly into `--results-dir` (default `transform/results/`) instead of a `transform/`
> subdirectory of it. Copies of all results and figures are in the ignored `transform/results/` and
> `transform/figures/` (dealiasing 2 in their `dealiasing2/` subdirectories).

## Problem description

The paper reports the throughput of the GPU (CUDA.jl) and Reactant code paths but no evidence that
their spherical harmonic transforms are as accurate as the CPU's. Wanted: round-trip errors and one-way
differences to the CPU for every backend at every truncation the paper reports (T32–T512) and at
T1024 (transform timings), in Float32, for 1 and 73 fields at once; after the first run also each
backend's error against an exact (Float64) transform.

## Background

The three variants run different code for the same transform:

| Variant | Architecture | Legendre transform | Fourier transform |
|---|---|---|---|
| `cpu` (reference) | `CPU()` | loops | FFTW; 73 fields chunked into the planned batch of 8 |
| `cuda` | `GPU()` | one kernel per direction below T128, bands of orders from T128 on | cuFFT, batched plans, GPU graphs |
| `reactant-gpu` | `ReactantDevice()` | bands of orders (batched matrix products) | truncated DFT in bands of rings |

The table is the expectation from the source. The settings actually constructed are recorded per
result and listed in `transform_summary.md`.

## Summary of changes

New files in `SpeedyWeather/verification/transform/` (no model code changed), using the shared files at
`SpeedyWeather/verification/`:

- `transform_common.jl`: input generation (randn with a fixed seed, projected by one CPU round trip),
  the diagnostics, norms and their breakdowns by degree, order and ring, the recorded transform
  settings, the results file.
- `run_transform.jl`: one variant per process. Builds, for every truncation, the CPU reference
  transform (registry entry `cpu`), the same in Float64 on the CPU, and the variant's transform, and
  runs all on the same input. Options include `--dealiasing` (default 3). Writes one JSON file with
  metadata (git commit, Julia and package versions, device, resolved transform settings and bands,
  planned FFT batches, script checksums, environment) and the errors per seed.
- `compare_transform.jl`: reads every results file of one dealiasing, no variant list. Writes the
  summary tables, a CSV, the errors-against-truncation figure (three panels) and breakdown figures with
  band edges. Uses the variants' `label` from the registry in the figures.
- `../backends/reactant.jl` (shared): `transform_functions(::ReactantDevice, ...)` compiles both directions
  (appended; the JW time stepper there is unchanged).
- `variants.jl` (the registry of the JW work) is used unchanged: a variant's `transform` and
  `architecture` entries are all that `run_transform.jl` needs.
- README section "Spectral transform round trips" in `SpeedyWeather/verification/README.md` (added by
  the JW work from the text written here).

What is measured for truncation T, batch K and seed, with S₀ the CPU reference, S₆₄ the same transform
in Float64 on the CPU and S the variant:

    c  = S₀⁻¹(S₀(randn))     input, the same for all variants (checked by checksum)
    g₀ = S₀(c), c₀ = S₀⁻¹(g₀), g₀₂ = S₀(c₀)      CPU reference, in every process
    g₁ = S(c)        one way to grid:      g₁ vs g₀,    error to grid:      g₁ vs S₆₄(c)
    c₂ = S⁻¹(g₁)     round trip spectral:  c₂ vs c
    g₂ = S(c₂)       round trip grid:      g₂ vs g₁
    c₁ = S⁻¹(g₀)     one way to spectral:  c₁ vs c₀,    error to spectral:  c₁ vs S₆₄⁻¹(g₀)

The CPU's own round trip (c₀ vs c, g₀₂ vs g₀) is the yardstick of the round trips and one-way
differences, its own error against Float64 (g₀ vs S₆₄(c), c₀ vs S₆₄⁻¹(g₀)) that of the errors against
Float64. Norms: relative l2, area-weighted on the grid and with weight 2 for orders m > 0 in spectral
space (Parseval, so both spaces are comparable), and relative max norm, both over all K fields. The value
reported is the largest over the three seeds.

## Testing and verification

- Smoke tests on the login node (A40) for all three variants before each production run, then the
  comparison script on the smoke results.
- Production on SLURM, Julia 1.12.2, `--project=SpeedyWeather/benchmark`, scripts run from frozen
  copies (`scripts_v1` for dealiasing 2, `scripts_v2` for dealiasing 3; identical to the repository
  files except the `label` field the JW work added to `variants.jl` afterwards, which the runs do not
  use; CRC32c of the scripts in every results file). Dealiasing 3: jobs 3792148/3792149 (CPU, AMD EPYC
  9554, 18 threads), 3792150/3792151 (CUDA, H100), 3792152/3792153 (Reactant GPU, H100), each split into
  T32–T512 and T1024, all exit 0, 5–20 min each. Dealiasing 2: jobs 3791735–3791740, all exit 0.
- Checks done by `compare_transform.jl`, all passed for both runs: the input, the CPU reference outputs
  and the Float64 reference outputs have the same checksums in all six processes, and the `cpu` variant
  reproduces the in-process reference bitwise (its one-way differences are exactly 0).
- Work directory (outside the repository): `/p/tmp/maxgelbr/code/claude_transform_2026-12-04/` with
  `results_dealiasing3/`, `figures_dealiasing3/` (main results), `results_dealiasing2/`,
  `figures_dealiasing2/` (first run), `logs/`, `jobs/`, `probes/`, and the frozen scripts as they ran
  (from the old location `SpeedyWeather/benchmark/verification/`). Copies of the results and figures in
  the repository (ignored by git): `SpeedyWeather/verification/transform/results/` and `figures/`, the
  first run in their `dealiasing2/` subdirectories. Figure and table paths below are relative to
  `SpeedyWeather/verification/transform/`; `probes/` is the work directory's.
- After the move the scripts were smoke-tested from the new location (CPU and Reactant GPU at T32; the
  same numbers as before), and `compare_transform.jl` regenerated `transform/figures/` from the copied
  results and reproduces the dealiasing-2 tables.

## Results (dealiasing 3, with the Float64 reference)

### Which cases ran

All cases: truncations 32, 43, 64, 86, 128, 171, 256, 342, 512 and 1024; K = 1 and 73; seeds 1–3;
variants `cpu`, `cuda` and `reactant-gpu`; dealiasing 3 (nlat_half 32 at T32 to 1024 at T1024). Nothing
failed or was dropped, T1024 fit on the H100 for both GPU variants. No other variants were run.

Resolved settings (read from the constructed transforms, the same as with dealiasing 2): `cuda` has no
Legendre bands up to T86, 1 band at T128, 4 bands T171–T512 and 16 at T1024; cuFFT with GPU graphs.
`reactant-gpu` has Legendre and DFT bands 1 / 1 up to T128, 4 / 4 T171–T512 and 16 / 16 at T1024, no
FFT plans. `full_precision = true` on all. On CUDA, K = 73 was pre-planned (planned batches 8, 16, 18,
33, 49, 73); K = 1 was planned on first use. On the CPU only K = 8 is planned, so K = 73 runs as chunks
of 8 plus one single column, as in the model.

### Table: K = 73, relative l2, max over seeds

| T | CPU round trip | CUDA / Reactant round trip (ratio) | CPU vs Float64 →grid / →spectral | CUDA vs Float64 (ratio) →grid / →spectral | Reactant vs Float64 (ratio) →grid / →spectral | one way to the CPU →grid: CUDA / Reactant |
|---|---|---|---|---|---|---|
| 32 | 1.70e-7 | 1.00 / 1.15 | 1.15e-7 / 1.04e-7 | 1.05 / 1.05 | 1.24 / 1.21 | 1.24e-7 / 1.52e-7 |
| 43 | 1.92e-7 | 0.98 / 1.15 | 1.29e-7 / 1.19e-7 | 1.02 / 1.03 | 1.23 / 1.21 | 1.40e-7 / 1.71e-7 |
| 64 | 2.16e-7 | 0.99 / 1.19 | 1.46e-7 / 1.38e-7 | 1.09 / 1.02 | 1.28 / 1.23 | 1.65e-7 / 1.96e-7 |
| 86 | 2.43e-7 | 0.98 / 1.21 | 1.61e-7 / 1.60e-7 | 1.05 / 1.01 | 1.31 / 1.22 | 1.76e-7 / 2.20e-7 |
| 128 | 2.77e-7 | 0.98 / 1.27 | 1.80e-7 / 1.87e-7 | 1.03 / 1.01 | 1.38 / 1.24 | 1.87e-7 / 2.53e-7 |
| 171 | 3.14e-7 | 0.99 / 1.29 | 2.00e-7 / 2.19e-7 | 1.06 / 1.01 | 1.42 / 1.24 | 2.08e-7 / 2.84e-7 |
| 256 | 3.61e-7 | 1.02 / 1.34 | 2.26e-7 / 2.58e-7 | 1.09 / 1.02 | 1.50 / 1.26 | 2.28e-7 / 3.30e-7 |
| 342 | 4.12e-7 | 1.01 / 1.36 | 2.52e-7 / 3.01e-7 | 1.07 / 1.02 | 1.54 / 1.26 | 2.40e-7 / 3.72e-7 |
| 512 | 4.81e-7 | 1.02 / 1.41 | 2.91e-7 / 3.58e-7 | 1.07 / 1.01 | 1.61 / 1.28 | 2.55e-7 / 4.38e-7 |
| 1024 | 6.51e-7 | 1.02 / 1.46 | 3.81e-7 / 4.99e-7 | 1.06 / 1.01 | 1.71 / 1.30 | 2.89e-7 / 5.91e-7 |

"CPU round trip" is spectral → grid → spectral → grid in grid space; the ratios are the variant's
round trip over it. "vs Float64" is the one-way error against the CPU transform in Float64 of the same
input; the ratios are the variant's error over the Float32 CPU's. The full tables (spectral space, max
norm, K = 1, one-way differences in both directions with ratios) are in
`figures/transform_summary.md`, every value per seed in `figures/transform_errors.csv`.

### Figure

`figures/transform_errors_K73.{png,pdf}`, three panels against truncation, CPU in gray,
solid in grid space (spectral → grid), dashed in spectral space (grid → spectral): round trip; one-way
difference to the CPU (with the CPU round trip); error against the CPU in Float64 (with the CPU's own).
Also for K = 1 and in the max norm. Breakdowns by degree, order and latitude with the band edges
marked: `transform_breakdown_T<T>_K<K>.{png,pdf}`.

### Findings

1. **With dealiasing 3 every error is rounding.** The CPU round trip grows from 1.7e-7 (T32) to
   6.5e-7 (T1024), like T^0.4; the CPU's own error against Float64 from 1.0–1.2e-7 to 3.8–5.0e-7. With
   dealiasing 2 the round trip of the same grid is not exact from about T86 on (see the first run
   below).
2. **CUDA is as accurate as the CPU.** Against Float64, CUDA's error is 1.01–1.09 times the CPU's
   at every truncation (l2, K = 73). In the max norm it is up to 2.4 times the CPU's (spectral → grid at
   T64: 5.7e-7 against 2.4e-7), at most 1.7e-6. Its round trip is 0.98–1.02 times the CPU's. Its one-way
   difference to the CPU (1.1–3.7e-7) is of the size of the CPU's own error against Float64 (0.76–1.08
   times it in spectral → grid).
3. **Reactant is 1.2–1.7 times less accurate than the CPU, still at rounding level.** Against Float64
   (l2, K = 73): grid → spectral 1.21–1.30 times the CPU's error, spectral → grid 1.24 times at T32
   rising to 1.71 times at T1024. Its error against Float64 grows like T^0.44–0.47, the CPU's like
   T^0.34 (spectral → grid) and T^0.45 (grid → spectral), so spectral → grid grows faster. At most
   6.5e-7 (l2) and 1.65e-6 (max norm). In the max norm its spectral → grid error is up to 3.2 times the
   CPU's (1.1e-6 at T512, 1.4e-6 at T1024). The round
   trip is 1.15–1.46 times the CPU's.
4. **No band-edge signature**, for 1, 4 or 16 bands, in the breakdowns by order (Legendre bands) or by
   latitude (truncated-DFT bands). Reactant's extra error in spectral → grid rises smoothly from the
   poles to the equator, to about twice the CPU's there at T1024; it is uniform in degree and order.
   Hypothesis, not tested: the truncated DFT sums all orders of a ring directly, so its rounding grows
   with the number of orders on the ring, unlike an FFT.
5. **K = 1 against K = 73.** CPU and Reactant: 0.99–1.03 times in every diagnostic. CUDA with K = 1 is
   *more* accurate in grid → spectral at T128–T342 and T1024: 0.43–0.82 times its K = 73 error against
   Float64, below the CPU's (e.g. 1.32e-7 against 3.02e-7 at T342), and at T1024 also in spectral →
   grid (0.71 times). Its round trip there is 0.61–0.86 times. This explains the first run's observation that CUDA's one-way difference to the CPU
   is larger with K = 1: it is further from the CPU because it is closer to exact. Cause of the
   difference between the paths not investigated (K = 1 takes an FFT plan made on first use and other
   kernel batch sizes).
6. Degree 0 is larger in the per-degree breakdowns on all backends, the CPU included. Inferred, not
   tested: the global mean of a field dominated by small scales, whose quadrature cancels.

### Probe: inputs dominated by the mean and the zonal mean

Lead from the JW verification: Reactant's difference to the CPU in the JW wave is almost purely zonal
mean (m = 0). The random inputs above have no large mean or zonal part. `probes/zonal_input_probe.jl`
(K = 73, one seed) uses (a) a temperature-like input 250 + 40 (cos²φ − ½) plus eddies of rms 1 and
(b) a vorticity-like input sin 2φ cos²φ (a zonal jet) plus eddies of rms 0.01. It measures the one-way
error against Float64, split into zonal mean / m = 0 and the rest (`probes/zonal_input_probe.log`).

| T256, ratio to the Float32 CPU's error | spectral → grid, zonal mean | spectral → grid, rest | grid → spectral, m = 0 | grid → spectral, m > 0 |
|---|---|---|---|---|
| CUDA, dealiasing 3 / 2 | 1.00 / 1.00 | 1.13 / 1.13–1.14 | 0.96–1.00 / 1.00–1.05 | 1.00–1.04 / 0.89–0.94 |
| Reactant, dealiasing 3 / 2 | 1.00 / 1.00 | 3.5–3.7 / 3.6–3.9 | 1.27–1.29 / 1.35–1.37 | 2.3–2.4 / 2.0 |

Ranges are over the two inputs. At T64 (dealiasing 3) Reactant's rest is 2.4 times (spectral → grid)
and 1.9–2.0 times (grid → spectral) the CPU's.

- For such inputs Reactant's extra error is in the eddies (m > 0), 2–3.9 times the CPU's, against
  1.2–1.7 times for the white random input. In absolute terms the spectral → grid error in the eddies
  of the temperature-like input at T256 is 2.9–3.1e-5 K on the CPU and 1.1e-4 K on Reactant, that is 1.1e-4
  relative to the eddies of rms 1 K and 4e-7 relative to the field.
- Its zonal-mean error equals the CPU's in spectral → grid and is 1.3 times in grid → spectral. An
  m = 0-dominated difference in the JW wave therefore does not come straight out of the transforms.
  Inferred, not tested: it would have to arise downstream.
- Hypothesis, not tested: the large zonal and global mean is summed together with the eddies in
  Reactant's direct DFT sums, so their rounding, which scales with the large mean, lands in all
  orders.

### Measured and assumed

Measured: every number above, the resolved settings, the planned batch sizes, identical inputs, CPU
outputs and Float64 outputs across processes, the probes. Assumed: that e3b44baf8 has the transform
code of the paper's benchmarks. The JW work found the paper's Reactant GPU benchmark ran from 48af875eb;
`git diff 48af875eb e3b44baf8` touches no file of SpeedyTransforms, SpeedyWeatherInternals, RingGrids
or LowerTriangularArrays (only the Zarr extension of SpeedyWeather). Also assumed: that compiling each
direction separately represents Reactant's transform inside the model's compiled time step, where XLA
could fuse across the two directions; that the Float64 CPU transform is exact to well below Float32
rounding with dealiasing 3 (its round trip is 1e-14 at T256, `probes/roundtrip_cause.log`, not
measured at every truncation). The chunking of K = 73 on the CPU follows from the source
(`_transform_chunked!`) and was not instrumented.

### Deviations from the plan

- Dealiasing 3 instead of the model default, and the Float64 reference (both at the user's request,
  see Revision log). The first run with dealiasing 2 followed the plan.
- Reactant: each direction compiled as its own program, the round trip calls both.
- K = 1 is a matrix with one column, not a vector (the model's single-layer variables are vectors;
  both route to the batch size 1).
- The round trip over l < 0.8 T (summary table) and the zonal-input probe were not in the plan.
- Results and figures are not committed: `results/` and `figures/` of the verification folder are
  ignored by git.

## First run: dealiasing 2 (the model default), without the Float64 reference

Same scripts (`scripts_v1`), same cases, the grid of the paper's runs. Results in
`results/dealiasing2/`, `figures/dealiasing2/`. K = 73, relative l2:

| T | CPU round trip | CUDA / Reactant round trip (ratio) | CPU round trip, l < 0.8 T | CUDA / Reactant (ratio) | one way →grid / →spectral, CUDA | one way →grid / →spectral, Reactant |
|---|---|---|---|---|---|---|
| 32 | 1.64e-7 | 1.03 / 1.18 | 1.32e-7 | 1.11 / 1.24 | 1.20e-7 / 1.18e-7 | 1.50e-7 / 1.46e-7 |
| 128 | 1.24e-6 | 1.00 / 1.02 | 2.21e-7 | 1.04 / 1.28 | 1.77e-7 / 1.90e-7 | 2.45e-7 / 2.47e-7 |
| 512 | 1.32e-4 | 1.00 / 1.00 | 3.99e-7 | 1.03 / 1.37 | 2.43e-7 / 3.06e-7 | 4.32e-7 / 4.56e-7 |
| 1024 | 1.07e-3 | 1.00 / 1.00 | 5.42e-7 | 1.03 / 1.42 | 2.79e-7 / 3.86e-7 | 5.86e-7 / 6.29e-7 |

- **The round trip on the model's grid is not exact.** From about T86 on the CPU round-trip error grows
  to 1.07e-3 at T1024 (max norm 3.8e-3 in grid space, 2.0e-2 in spectral space). It is the same in
  Float64 (`probes/roundtrip_cause*.log`: 1.22e-6 at T128, 1.37e-5 at T256, 1.07e-3 at T1024 in both
  precisions) and disappears on the full Gaussian grid or with dealiasing 3 (3–4e-7 in Float32,
  3–6e-14 in Float64 at T256). It sits at the highest degrees (above about 0.88 T), at middle orders and
  near ±65–70°. Measured: that it comes from the octahedral grid with dealiasing 2. Inferred, not
  measured: the mechanism, orders above a ring's Nyquist frequency on the shorter rings. All backends
  reproduce it to three digits.
- Over the lower degrees (l < 0.8 T) and in the one-way differences the backends compare as with
  dealiasing 3 (CUDA 1.02–1.11 times the CPU's round trip, Reactant 1.23–1.42 times).

## Documentation changes

None to the documentation pages. README section in `SpeedyWeather/verification/README.md`.

## Known limitations

- The Float64 reference is the same algorithm in Float64 on the CPU, not an independent transform. It
  is exact on this grid with dealiasing 3 (round trip to 1e-14); with dealiasing 2 it would carry the
  grid's inexactness, but the errors against it would still isolate rounding, since both precisions
  apply the same linear map.
- The main inputs are white-spectrum random fields. Model fields are dominated by the mean and zonal
  mean, for which Reactant's relative error is larger (probe above); the probe covers two input shapes,
  one seed and two truncations only.
- One GPU model (H100), one CUDA (6.4.1, runtime 13.4) and one Reactant version (0.2.308 in the
  benchmark environment).
- The CPU reference ran with 18 threads on the CPU node and 16 threads on the GPU nodes. Its outputs
  were bitwise identical everywhere (checksums).

## Future work

- If the paper should report errors for realistic fields: an input option in `run_transform.jl`
  (white random, zonal-mean dominated) instead of the probe script, run like the other cases.
- Where Reactant's extra error comes from (finding 4 and the probe): compare its Fourier and Legendre
  stages separately against Float64, e.g. at T256.
- Further variants via `variants.jl`. `reactant-cpu` and `cuda-matrix` are already in the registry,
  not run.
- The CUDA K = 1 path (finding 5), if it matters: compare the FFT and Legendre stages separately.
