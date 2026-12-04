# Dynamical-core verification across backends

Scripts that check whether the GPU and Reactant code paths reproduce the CPU reference: the
Jablonowski-Williamson baroclinic wave (a dynamical-core test of the whole model) and the round
trips of the spectral transform. Every run is in Float32, the model default. Both share the variant
registry `variants.jl`. In addition, `batching/` measures how much faster the model runs on the GPU
because it batches its spectral transforms. The scripts use the benchmark environment
(`--project=SpeedyWeather/benchmark`).

In the baroclinic wave, bitwise agreement is not expected: the backends order operations differently
and the flow is chaotic, so rounding differences grow. A backend's difference from the CPU reference
is therefore compared with a noise floor: the CPU reference started from an initial vorticity
perturbed at rounding level (relative 1e-7, several seeds).

## Files

Shared by the tests, in this directory:

| File | Purpose |
|---|---|
| `variants.jl` | Registry of the variants: architecture, spectral transform, backend packages, label. Everything variant-specific is here. |
| `common.jl` | Shared code: results file format, area weights, perturbation, metadata. |
| `backends/reactant.jl` | Reactant methods: the compiled transforms of `transform/run_transform.jl`. |

The Jablonowski-Williamson baroclinic wave, in `jw/`:

| File | Purpose |
|---|---|
| `jw/cases.jl` | The test cases: model setup, length, snapshot interval, stored fields. |
| `jw/run.jl` | One run: one case, one variant, one resolution, optionally perturbed. |
| `jw/compare_jw.jl` | Tables and figures from all runs found. |
| `jw/compare_runs.jl` | Bitwise comparison of two runs, e.g. for run-to-run reproducibility. |
| `jw/analysis/difference_structure.jl` | Where a difference to the reference sits: by latitude band, degree and zonal order. |
| `jw/analysis/implicit_inversion_error.jl` | Accuracy of the implicit operator's inverse, LU (CPU, CUDA) against Gauss-Jordan (Reactant). |

The spectral transform round trips, in `transform/`:

| File | Purpose |
|---|---|
| `transform/transform_common.jl` | Input, norms, breakdowns and results file of the transform round trips. |
| `transform/run_transform.jl` | One variant's transform round trips, one-way differences to the CPU and errors against the Float64 CPU transform at several truncations. |
| `transform/compare_transform.jl` | Tables and figures from all transform results found. |

The speedup from batching the transforms on the GPU, in `batching/`:

| File | Purpose |
|---|---|
| `batching/run_batching.jl` | Batched against split (one transform per variable) transforms on CUDA, PrimitiveWet at several truncations: timings and a correctness check. |
| `batching/report_batching.jl` | Table and figure from the batching results. |

Each test writes its results and figures into `results/` and `figures/` in its own directory, both
ignored by git.

## Jablonowski-Williamson baroclinic wave

### Running

Run each variant in its own process; only the backend packages of that variant are loaded:

```bash
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl cpu --truncation 64 --nlayers 8
for seed in 1 2 3; do
    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl cpu --truncation 64 --nlayers 8 --seed $seed
done
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl cuda --truncation 64 --nlayers 8
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl reactant-gpu --truncation 64 --nlayers 8
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/compare_jw.jl
```

`run.jl --help` and `compare_jw.jl --help` list the options. Results go to `jw/results/` and figures
to `jw/figures/` by default, or to `--results-dir` and `--figures-dir`. Use the same number of
threads for all CPU runs of one resolution. The two scripts in `jw/analysis/` print the diagnostics
quoted in the write-up (`docs/dev/2026-12/2026-12-04-dycore-verification-jw.md`); their usage is at
the top of each.

Measured time for the 15 days, without package loading and model setup but including Julia's
compilation of the first time step and the copies of the snapshots (`timing_s` in the results files;
2026-12-04, one H100, AMD EPYC 9554 with 16 threads):

| | T64L8 | T256L24 |
|---|---|---|
| `cpu` | 49 s | 85 min |
| `cuda` | 37 s | 81 s |
| `reactant-gpu` | 208 s compiling, then 17 s | 617 s compiling, then 35 s |

### Time stepping

Every variant runs the model's regular `run!` from an initial state it computes itself. The case's
model has an `ArrayOutput` that stores the grid variables in memory after `initialize!` (day 0) and
after every snapshot interval (1 day); after the run `run.jl` copies the stored snapshots to the
host and writes them out. The output interval also sets Δt, so all variants take the same steps:
the spin-up step of the leapfrog scheme, then the steps of one day at a time (on Reactant, `run!`
compiles these steps as one program and stores the snapshots between its calls). There is no NetCDF
output and no feedback; `compare_jw.jl` checks that Δt, the steps and the snapshot times match the
reference.

### Results files

One run writes `<run>.json` and `<run>.bin` into `<results-dir>/<case>_T<truncation>L<nlayers>/`.
`<run>` is the variant name, with `_seed<N>` for a perturbed initial state.

- `<run>.bin`: the snapshot fields as raw little-endian Float32, a column-major array of size
  (points, fields, snapshots) on the model's native grid. The values are exactly the model's: the
  logarithm of surface pressure in log(Pa), vorticity times the radius (the scaling during a run),
  temperature in K. Divide by the field's `scale` to get its units.
- `<run>.json`: the fields and their scales, the snapshot times and step counts, the global-mean
  surface pressure per snapshot, the git commit, the Julia and package versions, the device, the
  spectral transform and its options (bands, precision, graphs), the number format, Δt and the
  number of steps. Both are written after the run; `status` is `complete` unless a snapshot holds
  non-finite values.

## Spectral transform round trips

Round-trip errors of the spectral transform on every variant, its one-way differences to the CPU and
its errors against the CPU transform in Float64, against truncation, in Float32 (`transform/`:
`run_transform.jl`, `compare_transform.jl`, `transform_common.jl`). For truncation T, batch size K (fields transformed at
once) and seed, with S₀ the CPU reference (variant `cpu`, built in the same process), S₆₄ the same
transform in Float64 on the CPU and S the variant's transform:

    c  = S₀⁻¹(S₀(randn))   the input, identical for all variants (checked by checksum)
    g₁ = S(c)        one way to grid:      g₁ against S₀(c);  error to grid:      g₁ against S₆₄(c)
    c₂ = S⁻¹(g₁)     round trip spectral:  c₂ against c
    g₂ = S(c₂)       round trip grid:      g₂ against g₁
    c₁ = S⁻¹(S₀(c))  one way to spectral:  c₁ against S₀⁻¹(S₀(c));  error to spectral: c₁ against S₆₄⁻¹(S₀(c))

Yardsticks are the CPU reference's own round trip and its own error against Float64. Norms are
relative l2 (area-weighted on the grid, weight 2 for orders m > 0 in spectral space) and relative max,
over all K fields; breakdowns by degree, order and latitude ring are stored too. On Reactant both
directions are compiled (`transform_functions` in `backends/reactant.jl`).

```bash
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/transform/run_transform.jl cpu
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/transform/run_transform.jl cuda
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/transform/run_transform.jl reactant-gpu --truncations 1024 --name reactant-gpu_T1024
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/transform/compare_transform.jl
```

Defaults: truncations 32–1024, K = 1 and 73 (`9 nlayers + 1` with `--nlayers 8`), seeds 1–3, and
`--dealiasing 3`. With dealiasing 3 the transform on the octahedral Gaussian grid is exact in Float64,
so the round trip and the Float64 reference are at rounding level. With the model's default
dealiasing 2 the round trip is not exact at the highest degrees from about T86 on, the same in Float64
(about 1e-6 relative at T128, 1e-3 at T1024).

Results go to `transform/results/<name>.json` (`--results-dir`; `--name` defaults to the variant, use it
to split the truncations of one variant over several runs, `compare_transform.jl` merges them; it reads
the files directly in its `--results-dir` and compares one dealiasing at a time, `--dealiasing` selects
it if the directory has several). `compare_transform.jl` writes `transform_summary.md` (tables with
ratios to the CPU, resolved transform settings, checks), `transform_errors.csv` and the figures into
`transform/figures/` (`--figures-dir`). A new variant in
`variants.jl` appears in the tables and figures without changes.

## Transform batching on the GPU

How much faster the PrimitiveWet model runs on CUDA because the dynamical core transforms many
layer-variables in one call. For example, the tendencies of vorticity, divergence, temperature,
humidity, their fluxes and surface pressure are 9L+1 columns of one fused array, transformed in one
call. Write-up: `docs/dev/2026-12/2026-12-04-transform-batching-verification.md`.

```bash
julia --threads=1 --project=SpeedyWeather/benchmark SpeedyWeather/verification/batching/run_batching.jl
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/batching/report_batching.jl
```

Two models per resolution, both with the FFT + Legendre `SpectralTransform`, also below T100 where the
model's default on the GPU is the dense matrix transform:

- **batched**: the GPU default `transform_batch`, every call is one batched transform;
- **split**: `transform_batch = [1, nlayers]`, and `run_batching.jl` adds a method of
  `SpeedyTransforms._needs_chunking` that makes this transform split its calls as on the CPU
  (`_transform_chunked!`): chunks of `nlayers` columns, the rest one at a time. That is one transform
  per variable, e.g. 73 columns become 10 calls. Only the transforms are split; the other operations on
  the fused arrays stay batched.

Setting `transform_batch = [1, nlayers]` alone would not change anything on the GPU: a batch size that
was not planned in advance is planned on its first call and cached.

The timing is that of the benchmarks' `run_benchmark!` (`benchmark/benchmark_suite.jl`, whose helpers
are reused): the same steps (with `--length 2`, as the paper benchmarks), a warm-up, and every timed run
reset to the same initial state so the captured CUDA graphs are replayed. There are 10 timed runs per arm
and round and 2 rounds; the order of the arms swaps between rounds. Speedup = median time split / median
time batched. Before timing, both arms and the CPU model run 10 steps from the same initial state, and
their prognostic variables are compared to the batched arm. The split must not differ more than the CPU
model does. The script stops if the split transform has plans for any batch size other than 1 and
`nlayers`, i.e. if the chunking did not take effect.

Defaults: T32, 43, 64, 86, 128, 171, 256, 342 and 512 with 8 layers (`--truncations`, `--nlayers`). One
results file per resolution, `batching/results/T<truncation>L<nlayers>.json`: all timed runs, SYPD and
speedup, the batch sizes planned and the number of CUDA graphs per size, the check, the device, the
commit and the package versions. An existing file is skipped unless `--overwrite`, so a preempted job can
be requeued. `report_batching.jl` writes `batching_summary.md`, `batching.csv` and `batching.{png,pdf}`
into `batching/figures/`. The figure is formatted as the PrimitiveWet figure of the documentation's
benchmarks page and reuses its helpers (`docs/benchmark_figures.jl`, the Nvidia GPU's colour there).

Result (2026-12-04, one H100, L8; details in the write-up): batching the transforms makes the whole time
step 3.5× faster at T32, 4.0–4.5× from T43 to T342, and 4.2× at T512. The speedup is the same in both
rounds to within 0.01. At T128–T512 the batched SYPD matches the benchmark README's gpu-nvidia LT+FFT
rows within 1%. The split is bitwise identical without Legendre bands (and at T171); with bands it
differs at rounding level, less than the CPU model does. The full sweep takes 34 min on one H100
(job script: 16 CPUs, 64 GB, `gpupreempt`).

## Adding a variant

Add one entry to `VARIANTS` in `variants.jl`, e.g. Reactant on the CPU or the dense matrix
transform (`reactant-cpu` and `cuda-matrix` are there as examples). Then run `run.jl <name>` for each
resolution, or `run_transform.jl <name>`. `compare_jw.jl` compares every unperturbed run it finds,
and `compare_transform.jl` every transform result, so the new variant appears in their tables and
figures without changes. Its `label` (e.g. "Reactant GPU") names it in the figures;
`compare_jw.jl` colours the variants in alphabetical order of their names.
