# Fourier sums as the Fourier stage of the `SpectralTransform` at low resolution on the GPU architectures

> Status: **planned**, deferred. Not to be started before the DFT in bands of [`2026-12-14-gpu-fourier-stage.md`](2026-12-14-gpu-fourier-stage.md) is implemented and measured on an H100. On an A40 the Fourier sums of Breeze.jl#1328 are the fastest Fourier stage at T32 and T64, but only 4 % and 9 % ahead of the DFT in bands in a time step.

Date of initial draft: 2026-12-14

Base revision: 1c8442523520506792d68a7b042526f7481380f8 (`mg/more-transform-things`, the head of #1450)

## Originating prompt

> delay phase 3 for now, we first only concentrate on the DFT. Make a completely seperate plan for the Fourier sums for low resolution for later.
>
> In the end we also want an addtional comparison benchmark with CUDA.jl: compare matrix transform (when possible due to memoery), DFT and cuFFT with Grpahs.

"Phase 3" is the phase "Fourier sums for low resolution" of `2026-12-14-gpu-fourier-stage.md` as it stood
before this split. The second paragraph of the prompt is phase 5 of that plan, not of this one.

## Revision log

- 2026-12-14: initial draft, split off from `2026-12-14-gpu-fourier-stage.md`. All numbers are from the probes
  of that plan on an A40.
- 2026-12-15, a finding of the other plan that belongs here (no prompt of the user): the DFT in bands is
  launch-bound for few columns at low resolution. On the H100 its stage takes 0.05 ms for one to eighteen
  columns from T32 to T86, with either layout of its matrices, so that the smaller matrices of the four-point
  symmetry of 2026-12-15 gain nothing there, and the `ShallowWaterModel`, which transforms one to three
  columns per call, became 8 % slower with it at T86 (progress file of the other plan). The probe of phase 0 of that plan had the folded sums at
  0.041 ms against 0.051 ms for one column at T64. Phase 0 of this plan should therefore also time the
  `ShallowWaterModel` and the `BarotropicModel`, not only the `PrimitiveWetModel`.

## Problem description

On the GPU architectures the Fourier stage of the `SpectralTransform` is one FFT per ring and hemisphere,
replayed from a CUDA graph on CUDA. The other plan replaces it with a truncated discrete Fourier transform
(DFT) as batched matrix products in bands of rings, as Reactant has it. Breeze.jl#1328 proposes another DFT:
the Fourier sums of every ring evaluated directly in one kernel. On an A40 these sums are the fastest of the
three at T32 and T64 and the slowest of the two DFTs from T128 on.

The question of this plan: once the DFT in bands is in, is a second DFT for low resolution worth a second
code path, a keyword and a default? It is, if it gains enough at T32 and T64 on the H100, or if a GPU backend
turns out to need a Fourier stage without batched matrix products.

Terms as in the other plan: a *column* is one layer of one variable (a `PrimitiveWetModel` with 8 layers
transforms 73 columns from the grid and 33 and 18 to the grid per time step), a *round trip* is one call in
each direction.

## Background

### The Fourier sums of Breeze.jl#1328

`_fourier_analysis!`, `_folded_fourier_analysis!`, `_fourier_synthesis!` and `_folded_fourier_synthesis!` in
`ext/BreezeSpeedyWeatherExt/operator/batched_transform.jl` (at `ebcda63`):

- **Plain sums.** From the grid one thread per (ring, order, column) sums the n points of the ring times
  exp(-2πi m i / n); to the grid one thread per (grid point, column) sums the orders of its ring. The only
  table is exp(2πi t / n) per ring, indexed by m i mod n, which is kept by an addition and a conditional
  subtraction in the loop.
- **Folded sums**, for rings with a multiple of four points: the four points ±λ and π ± λ share their cosine
  and sine up to signs, so a sum has a quarter of the terms. Every ring of all nine grid types of RingGrids
  has a multiple of four points (checked at five resolutions each).
- Only the orders that the Legendre stage keeps on a ring are computed. One kernel launch for all rings and
  columns of a direction, no plans, no CUDA graph, no matrices, no scratch memory beyond that of the
  transform.
- Breeze uses them up to about T170 and paired FFTs above, chosen by a cost model fitted on an H100: the sums
  cost in proportion to columns × truncation³ (22 µs per column and direction at T256).

Its authors offer a pull request for them on top of #1450.

### Measurements on an A40

From the other plan ("Three-way comparison on an A40"; `dev/fourier_sums.jl` and `dev/probe_three_way.jl` in
`/p/tmp/maxgelbr/code/claude_dft_kernel_2026-12-14/`). The kernels were rewritten for the scratch memory of
the `SpectralTransform`, so that the sums are a drop-in for `_fourier_batched!`, launched once per hemisphere.
They agree with the FFTs to 3e-7 (T32) to 1.2e-6 (T512) relative to the largest value in Float32 (folded;
7e-7 to 2.8e-6 plain).

Round trip of the Fourier stage [ms], in bold the fastest:

| | Columns | cuFFT in graphs (today) | DFT in bands, as on Reactant | Fourier sums, folded | Fourier sums, plain |
| --- | --- | --- | --- | --- | --- |
| T32 | 18 | 0.336 | 0.063 | **0.034** | 0.036 |
| T32 | 33 | 0.343 | 0.063 | **0.034** | 0.048 |
| T32 | 73 | 0.354 | 0.079 | **0.040** | 0.065 |
| T64 | 18 | 0.787 | 0.095 | **0.058** | 0.114 |
| T64 | 33 | 0.828 | 0.101 | **0.073** | 0.149 |
| T64 | 73 | 0.941 | 0.155 | **0.132** | 0.295 |
| T128 | 18 | 2.044 | **0.226** | 0.236 | 0.630 |
| T128 | 33 | 2.138 | **0.282** | 0.364 | 1.022 |
| T128 | 73 | 2.326 | **0.516** | 0.698 | 2.127 |
| T256 | 18 | 4.993 | **0.973** | 1.492 | 4.889 |
| T256 | 33 | 5.251 | **1.142** | 2.626 | 8.717 |
| T256 | 73 | 5.969 | **2.095** | 5.599 | 18.99 |

Time step of the `PrimitiveWetModel` with 8 layers [ms] (median of three short runs, all finite):

| | Default today | DFT in bands, as on Reactant | Fourier sums, folded |
| --- | --- | --- | --- |
| T32 | 1.109 (`MatrixSpectralTransform`) | 1.057 | **1.018** |
| T64 | 1.893 (`MatrixSpectralTransform`) | 1.226 | **1.125** |
| T128 | 4.725 (cuFFT in graphs) | **1.808** | 1.955 |
| T256 | 12.70 (cuFFT in graphs) | **6.363** | 9.225 |

- In the stage alone the folded sums are 1.9 times faster than the DFT in bands at T32 and 1.2 to 1.6 times
  at T64, which is 0.02 to 0.04 ms per round trip. At T128 the two are level with 18 columns and the DFT in
  bands is ahead with more; at T256 it is 1.5 to 2.7 times faster.
- In a time step the sums are 4 % ahead at T32 and 9 % at T64. The three runs of a configuration differ by
  15 to 23 % at T64, so these differences are not resolved by the measurement.
- Folding matters from T64 on: the plain sums are 2 to 3.5 times slower than the folded ones there.

### What speaks for and against a second DFT

For:

- The fastest Fourier stage at T32 and T64 on the A40, where both stages are bound by their kernel launches
  (two against two kernels and a matrix product per direction).
- Plain KernelAbstractions without `NNlib.batched_mul!`: the same code on CUDA, AMDGPU, Metal and the CPU
  backend. The banded stages rest on cuBLAS, rocBLAS and MPSGraph, and the Legendre bands are not the default
  on AMDGPU because they were not measured there.
- No matrices and no scratch vectors. At low resolution this hardly counts: the matrices of the DFT in bands
  are 2.5 MB at T64 and 20 MB at T128.
- The simplest of the three stages: four kernels, a few index tables and one table of twiddles.

Against:

- A second code path, keyword and default for a gain of a few percent of a time step at the two lowest
  resolutions, where a model already runs at thousands of simulated years per day.
- The cost grows with columns × truncation³, so the default has to switch to the DFT in bands by truncation,
  and a model with many more columns per call than ours (Breeze with 392) would need the switch earlier.

## Summary of changes

Nothing here starts before the other plan has reached its phase 2 (the DFT in bands on the GPU
architectures and the default transform at low resolution) and this plan is signed off.

### Phase 0: decide whether to start

1. The stage lines of the sums on the H100 are recorded by phase 0 of the other plan (`probe_three_way.jl`
   times them at no extra cost).
2. `time_step_sums.jl` with `FOURIER=folded` on the H100 at T32, T43, T64, T86 and T128 with 8 layers against
   the implemented DFT in bands, with ten timed runs per configuration instead of three (`REPEATS=10`): the
   differences to be resolved are a few percent.
3. The state of the DFT in bands on AMDGPU and Metal by then: is it the default there, and is it faster than
   the FFTs?

*Gate:* the sums are at least 5 % faster on the time step of the `PrimitiveWetModel` at T32 or T64 on the
H100 than the DFT in bands, or a backend has no faster Fourier stage than FFTs without them. Otherwise this
plan is closed as not pursued.

### Phase 1: Fourier sums in SpeedyTransforms

- New file `SpeedyTransforms/src/fourier_sums.jl`: the four kernels (plain and folded, both directions), the
  function that builds their tables on the host, and the two functions that launch them. Either written here
  from the kernels of the probe, or as the pull request that the authors of Breeze.jl#1328 offer.
- The kernels compute exactly what the FFTs of a ring compute, into the same scratch memory. Longitude
  offsets, solid angles and the Legendre stage (kernels or bands) stay as they are, and every grid works. The
  folded kernels are used where every ring has a multiple of four points, the plain ones are the fallback.
- Beyond the probe: an odd number of rings (the ring on the Equator is transformed once, its southern slot is
  zero, as today), fewer columns than `S.nlayers`, `add` for the inverse (the folded kernel writes the points
  at λ = 0, π/2, π and 3π/2 twice, which must not accumulate twice), views into a fused parent as the model
  passes them, one launch per direction for both hemispheres.
- Fields of the `SpectralTransform`: the tables as `Int32` matrices and the twiddles as a complex matrix,
  empty when unused. These are array types the struct already has as parameters, so no new type parameter
  (`test/type_name_length.jl` to be checked against the state after the other plan).
- Keyword `fourier_sums::Bool = default_fourier_sums(architecture, spectrum, grid)`, a `Bool` field as
  `gpu_graphs` is. With `true` no FFT plans are made, no graph is captured and no DFT matrices are built. It
  excludes `dft_bands > 0` (an `ArgumentError` if both are asked for).

*Gate:* agrees with the FFT stage on the CPU to rounding in Float64 on all grids; the GPU tests pass on CUDA.

### Phase 2: defaults

- `default_fourier_sums` per backend, as `default_legendre_bands` and `default_dft_bands`: `true` up to the
  truncation that phase 0 finds on the H100 (on the A40 that would be T64 or T86), `false` above, on the CPU
  and on Reactant. On AMDGPU and Metal by measurement.
- The default by truncation assumes the column counts of our models. The docstring says so and names the
  keyword for models with many more columns per call.
- `WhichTransform` is not touched: it is set by the other plan.

*Gate:* the benchmark suite (`manual_benchmarking.jl gpu`) shows no configuration slower than its stored
result by more than its spread, and the low resolutions faster by what phase 0 measured.

### Phase 3: documentation, changelog, benchmarks

See "Documentation changes". A line in `CHANGELOG.md`, `SpeedyTransforms` version bumped as its state then
requires. The Fourier sums become a fourth transform of the comparison suite of the other plan
(`benchmark202`, value `:sums` of `transform_kind`).

## Testing and verification

- `SpeedyTransforms/test/spectral_transform.jl` (CPU backend of KernelAbstractions, `--check-bounds=yes`), a
  testset for the Fourier sums: both directions against the FFT stage ring by ring (FFTW) in Float64 (1e-13)
  and Float32; plain and folded kernels; full and octahedral Gaussian, Clenshaw-Curtis (odd number of rings),
  HEALPix and OctaHEALPix grids; one and several columns, fewer than `S.nlayers`; `add`; a non-monotonic
  Legendre shortcut; scratch memory filled with NaN before; the whole transform with `fourier_sums = true`
  against the default, with and without `legendre_bands`; the defaults and the exclusion of `dft_bands`.
- `SpeedyWeather/test/GPU/spectral_transform.jl` (CUDA and AMDGPU on Buildkite, Metal on GitHub): the same
  against the CPU and against the FFT stage on the device, views into a larger array, the default of the
  backend. `SpeedyWeather/test/GPU/primitive_wet.jl`: a short run with `fourier_sums = true` without NaNs.
- `test/type_name_length.jl`, the JET tests and the Enzyme rules of SpeedyTransforms keep passing.
- Accuracy: a sum of n terms in sequence has a larger rounding error than an FFT (3e-7 to 1.2e-6 against the
  FFT stage in Float32, see above). Ten steps of the `PrimitiveWetModel` on the GPU against the CPU.
- Performance: phase 0, then the benchmark suite against its stored results and the quick regression check
  (`regression.jl check`).

## Documentation changes

- `docs/src/speedytransforms.md`: the Fourier sums next to the FFTs in graphs and the DFT in bands, when
  which is the default, timings.
- Docstrings of `SpectralTransform`, `default_fourier_sums` and the new functions.

## Known limitations

- All numbers are from an A40 on a shared login node. At T32 and T64 the difference between the two DFTs in
  a time step is inside the spread of the runs.
- The probe kernels were run only on the octahedral Gaussian grid, with an even number of rings, without
  `add`, and with one launch per hemisphere.
- Nothing was measured on AMDGPU or Metal, the backends for which the argument "no BLAS" would count.
- The cost model of Breeze (columns × truncation³) was fitted on an H100 with its column counts; it was not
  refitted here.

## Future work

- A choice per call by the number of columns, for callers with both few and many columns per call.
- The sums on the CPU, where FFTW is the Fourier stage today.

## Open questions

1. **Who writes phase 1**: here from the probe kernels, or the pull request offered by the authors of
   Breeze.jl#1328, reviewed against the list "Beyond the probe"?
2. **The gate of 5 %**: is that the right bar for a second code path, or should the sums only come if a
   backend needs them?
3. **One keyword for the Fourier stage** (`fourier = :fft`, `:bands`, `:sums`) in place of `gpu_graphs`,
   `dft_bands` and `fourier_sums` next to each other? That would change the interface of the other plan as
   well and is better decided there.
