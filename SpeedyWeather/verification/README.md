# Dynamical-core verification across backends

Scripts that check whether the GPU and Reactant code paths reproduce the CPU reference: the
Jablonowski-Williamson baroclinic wave (a dynamical-core test of the whole model). Every run is in
Float32, the model default. The variants are defined in the registry `variants.jl`. In addition,
`batching/` measures how much faster the model runs on the GPU because it batches its spectral
transforms, and `fourier/` how long a spectral transform takes with each of the three Fourier transforms
of the CUDA backend and with the matrix transform. The scripts use the benchmark environment (`--project=SpeedyWeather/benchmark`).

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

The Jablonowski-Williamson baroclinic wave, in `jw/`:

| File | Purpose |
|---|---|
| `jw/run.jl` | One run: one variant, one resolution, optionally perturbed. |
| `jw/compare_jw.jl` | The two figures per resolution from all runs found. |

The speedup from batching the transforms on the GPU, in `batching/`:

| File | Purpose |
|---|---|
| `batching/run_batching.jl` | Batched against split (one transform per variable) transforms on CUDA, PrimitiveWet at several truncations: timings and a correctness check. |
| `batching/report_batching.jl` | Table and figure from the batching results. |

The Fourier transforms of the CUDA backend, in `fourier/`:

| File | Purpose |
|---|---|
| `fourier/run_fourier.jl` | cuFFT without graphs, cuFFT with graphs, the truncated DFT in bands and the matrix transform on CUDA: the time of a complete spectral transform of 73 and of 8 layers at several truncations, and a correctness check. |
| `fourier/report_fourier.jl` | Tables and figure from those results. |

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
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl reactant-gpu-noshift --truncation 64 --nlayers 8
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/compare_jw.jl
```

`run.jl --help` lists the options. Results go to `jw/results/` and figures to `jw/figures/` by
default, or to `--results-dir` and `--figures-dir`. Use the same number of threads for all CPU runs of
one resolution.

`compare_jw.jl` compares every unperturbed run in a `jw_T<T>L<L>/` directory with the unperturbed
`cpu` run, the perturbed `cpu` runs are the noise floor. Per resolution it writes:

- `jw_T<T>L<L>_differences.{png,pdf}`: the area-weighted rms difference to the reference against time
  for surface pressure, lowest-layer vorticity and lowest-layer temperature, and the absolute difference
  of the global-mean surface pressure. Days after day 9 are shaded.
- `jw_T<T>L<L>_maps_day9.{png,pdf}`: surface pressure, lowest-layer vorticity and the surface-pressure
  difference to the reference at day 9, one row per run. The reference's row shows a perturbed run's
  difference.

Measured time for the 15 days, without package loading and model setup but including Julia's
compilation of the first time step (2026-12-04, one H100, AMD EPYC 9554 with 16 threads):

| | T64L8 | T256L24 |
|---|---|---|
| `cpu` | 49 s | 85 min |
| `cuda` | 37 s | 81 s |
| `reactant-gpu` | 208 s compiling, then 17 s | 617 s compiling, then 35 s |

### Time stepping

Every variant runs the model's regular `run!` from an initial state it computes itself. The model has
an `ArrayOutput` that stores the grid variables in memory after `initialize!` (day 0) and then every
day; after the run `run.jl` copies the stored snapshots to the host and writes them out. The output
interval also sets Δt, so all variants take the same steps (on Reactant, `run!` compiles the steps of
one day as one program and stores the snapshots between its calls). `compare_jw.jl` checks that Δt and
the snapshot days match the reference.

### Results files

One run writes `<run>.json` and `<run>.bin` into `<results-dir>/jw_T<truncation>L<nlayers>/`.
`<run>` is the variant name, with `_seed<N>` for a perturbed initial state.

- `<run>.bin`: the snapshot fields as raw little-endian Float32, a column-major array of size
  (points, fields, snapshots) on the model's native grid. The values are exactly the model's: the
  logarithm of surface pressure in log(Pa), vorticity times the radius (the scaling during a run),
  temperature in K. Divide by the field's `scale` to get its units.
- `<run>.json`: the fields and their scales, the snapshot days, the resolution, Δt, the device, the
  git commit and the Julia and package versions. Both are written after the run; `status` is
  `complete` unless a snapshot holds non-finite values. Older results files hold more metadata; they
  are read the same way.

## Transform batching on the GPU

How much faster the PrimitiveWet model runs on CUDA because the dynamical core transforms many
layer-variables in one call. For example, the tendencies of vorticity, divergence, temperature,
humidity, their fluxes and surface pressure are 9L+1 columns of one fused array, transformed in one
call. Write-up: `docs/dev/2026-12/2026-12-04-transform-batching-verification.md`.

```bash
julia --threads=1 --project=SpeedyWeather/benchmark SpeedyWeather/verification/batching/run_batching.jl
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/batching/report_batching.jl

# with the truncated DFT in bands, the model's default Fourier transform on the GPU
julia --threads=1 --project=SpeedyWeather/benchmark SpeedyWeather/verification/batching/run_batching.jl \
    --dft --results-dir SpeedyWeather/verification/batching/results/dft
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/batching/report_batching.jl \
    --results-dir SpeedyWeather/verification/batching/results/dft --figures-dir SpeedyWeather/verification/batching/figures/dft
```

Two models per resolution, both with the `SpectralTransform` and FFTs as its Fourier transform
(`dft_bands = 0`), or with `--dft` the truncated DFT in bands; the Legendre transform is the default of the
truncation in both:

- **batched**: the GPU default `transform_batch`, every call is one batched transform;
- **split**: `transform_batch = [1, nlayers]`, and `run_batching.jl` adds methods of
  `SpeedyTransforms._needs_chunking` and `_largest_planned_batch` that make this transform split its
  calls as on the CPU (`_transform_chunked!`): chunks of `nlayers` columns, the rest one at a time. That
  is one transform per variable, e.g. 73 columns become 10 calls. Only the transforms are split; the
  other operations on the fused arrays stay batched. On the CPU the chunks are the batch sizes of the
  FFT plans; the script gives them explicitly, as the DFT has no FFT plans.

Setting `transform_batch = [1, nlayers]` alone would not change anything on the GPU: with FFTs a batch
size that was not planned in advance is planned on its first call and cached, and the DFT takes any number
of columns in one call.

The timing is that of the benchmarks' `run_benchmark!` (`benchmark/benchmark_suite.jl`, whose helpers
are reused): the same steps (with `--length 2`, as the paper benchmarks), a warm-up, and every timed run
reset to the same initial state so the captured CUDA graphs are replayed. There are 10 timed runs per arm
and round and 2 rounds; the order of the arms swaps between rounds. Speedup = median time split / median
time batched. Before timing, both arms and the CPU model run 10 steps from the same initial state, and
their prognostic variables are compared to the batched arm. The split must not differ more than the CPU
model does. The script stops if the chunking did not take effect: if the split transform did not chunk
the 9L+1 columns of the tendencies, if the batched one chunked anything, or, with FFTs, if the split
transform has plans for any batch size other than 1 and `nlayers`.

Defaults: T32, 43, 64, 86, 128, 171, 256, 342 and 512 with 8 layers (`--truncations`, `--nlayers`). One
results file per resolution, `batching/results/T<truncation>L<nlayers>.json`: all timed runs, SYPD and
speedup, the batch sizes planned (FFTs only) and chunked, the number of CUDA graphs per size, the
Fourier transform, the check, the device, the commit and the package versions. An existing file is skipped unless `--overwrite`, so a preempted job can
be requeued. `report_batching.jl` writes `batching_summary.md`, `batching.csv` and `batching.{png,pdf}`
into `batching/figures/`. The figure is formatted as the PrimitiveWet figure of the documentation's
benchmarks page and reuses its helpers (`docs/benchmark_figures.jl`, the Nvidia GPU's colour there).

Result (2026-12-04, one H100, L8; details in the write-up): batching the transforms makes the whole time
step 3.5× faster at T32, 4.0–4.5× from T43 to T342, and 4.2× at T512. The speedup is the same in both
rounds to within 0.01. At T128–T512 the batched SYPD matches the benchmark README's gpu-nvidia LT+FFT
rows within 1%. The split is bitwise identical without Legendre bands (and at T171); with bands it
differs at rounding level, less than the CPU model does. The full sweep takes 34 min on one H100
(job script: 16 CPUs, 64 GB, `gpupreempt`).

## Fourier transforms on the GPU

How long a complete spectral transform (Legendre and Fourier transform) takes on CUDA with each of the
three Fourier transforms that the `SpectralTransform` has there, and with the `MatrixSpectralTransform`.
Only the transform is timed, not a model. On a reduced grid the rings have different numbers of points, so
FFTs are one per latitude ring and hemisphere, hundreds of small ones per transform:

- **cuFFT without graphs** (`dft_bands = 0, gpu_graphs = false`): every FFT is launched on its own;
- **cuFFT with graphs** (`dft_bands = 0, gpu_graphs = true`): the FFTs of a transform are recorded into a
  CUDA graph and replayed with one launch;
- **truncated DFT in bands** (`dft_bands > 0`, the default up to T1024): only the orders up to the
  truncation, as batched matrix products of cuBLAS, one per band of rings;
- **matrix transform** (`MatrixSpectralTransform`): the whole transform as one dense matrix per direction.
  Its two matrices need 5 GB at T128, 17 GB at T171 and 82 GB at T256, so it is only run where they take
  at most half the memory of the device (up to T171 on an H100 or A40).

```bash
julia --threads=1 --project=SpeedyWeather/benchmark SpeedyWeather/verification/fourier/run_fourier.jl
julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/fourier/report_fourier.jl
```

The transforms are built as a model with 8 layers builds them (`--nlayers`); the three
`SpectralTransform`s only differ in these keywords, their Legendre transform is the default of the
truncation. Timed
are transforms of 73 layers (9 × 8 + 1, all tendencies of the `PrimitiveWetModel` in one call, the largest
transform of a time step) and of 8 layers (one variable), from spectral to grid and from grid to spectral.
Every transform uses the same arrays in all its calls, as in a model, so that the CUDA graphs captured on
the first call are replayed. A timed run is a number of transforms in one direction with one
synchronisation of the device at the end; that number is the same for all transforms and is chosen so
that a run takes about half a second with cuFFT without graphs. There are 10 timed runs per transform and
round and 3 rounds, the order rotates from round to round. Before timing, all transforms and the CPU
transform take the same coefficients to the grid and back, and their results are compared to those with
graphs: the FFTs with and without graphs are the same computation, the DFT and the matrix transform must
only differ in rounding, by about as much as the CPU transform does.

Defaults: T32, 43, 64, 86, 128, 171, 256, 342 and 512 (`--truncations`). One results file per truncation,
`fourier/results/T<truncation>L<nlayers>.json`, with both numbers of layers: all timed runs, the medians
per direction, the speedups, the number of CUDA graphs, the check, the device, the commit and the package
versions. An existing file is skipped unless `--overwrite`. `report_fourier.jl` writes
`fourier_summary.md`, `fourier.csv` and the figure `fourier.{png,pdf}` into `fourier/figures/`: the time
of a transform to grid and back against truncation, one panel for 8 and one for 73 layers.


## Adding a variant

Add one entry to `VARIANTS` in `variants.jl`, e.g. Reactant on the CPU or the dense matrix
transform (`reactant-cpu` and `cuda-matrix` are there as examples). Then run `run.jl <name>` for each
resolution. `compare_jw.jl` compares every unperturbed run it finds, so the new variant appears in its
figures without changes. Its `label` (e.g. "Reactant GPU") names it in the figures;
`compare_jw.jl` colours the variants in alphabetical order of their names.
