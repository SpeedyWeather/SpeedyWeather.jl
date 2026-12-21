# The Fourier stage of the `SpectralTransform` on the GPU architectures, after Breeze.jl#1328

> Status: **in progress**. Phases 0, 1 and 2 are committed (`0a889f94`): the truncated DFT in bands of rings is the Fourier transform of the `SpectralTransform` with CUDA, sharing its bands and matrices with Reactant, and the models use the `SpectralTransform` at every resolution on every architecture. Phases 3 and 4 are committed too (`c8c22673`, 2026-12-15): the four-point symmetry of the rings on all architectures (half the matrices; on an H100 the `PrimitiveWetModel` 15 % faster per time step at T512 with 8 layers, 7 % at T256, Reactant 2 % at T256 and 8 % at T512), one DFT matrix per band for both directions also on Reactant (0.4 to 1.0 % slower per time step than with two copies, job 4032985), the DFT as the default with CUDA up to T1024, one matrix for all rings of a full grid; paired FFTs, one batched FFT for full grids and the changes to the Legendre kernels did not meet their gates and are not implemented. Phase 5 (a comparison suite in the benchmark suite) is dropped on the user's word. The `ShallowWaterModel` is 8 % slower at T86 with the four-point symmetry on the H100, which the user accepted. Still to do (section "To do"): run the new defaults with Metal and AMDGPU, the line in `CHANGELOG.md`, the timing of Reactant's one matrix, the merge with `dft_shift` of #1478 on the pull-request branch. The Fourier sums of Breeze.jl#1328 are deferred to [`2026-12-14-gpu-fourier-sums.md`](2026-12-14-gpu-fourier-sums.md). Progress is logged in [`2026-12-14-gpu-fourier-stage-progress.md`](2026-12-14-gpu-fourier-stage-progress.md).

Date of initial draft: 2026-12-14

Base revision: 1c8442523520506792d68a7b042526f7481380f8 (`mg/more-transform-things`, the head of #1450 that Breeze benchmarked)

## Originating prompt

> Analyze the suggestions made in https://github.com/NumericalEarth/Breeze.jl/pull/1328
>
> We previously trialed DFTs with CUDA.jl but didn't find them faster, is that different there? Can we improve our implementation here further?
>
> Also take note of our past implementation notes 2026-12-01-banded-legendre-gpu.md and 2026-10-16-reactant-spectral-transform.md
>
> Make a new plan and progress file for this investigation

## Revision log

- 2026-12-14: initial draft, after reading the pull request (description, discussion and
  `ext/BreezeSpeedyWeatherExt/operator/batched_transform.jl` at `ebcda63`) and a first probe on an A40.
- 2026-12-14, after review of the first draft:

  > I think you missed the DFTs we have now for Reactant. I briefly also tested them for regular CUDA and didn't find them to be faster. This implementatin isn't anywhere in a branch anymore. But bascially this should be a three way comparion between cuFFT with Graphs, a DFT implemention like we have with Reactant, and what is suggested in the Breeze PR.

  The first draft had the DFT of Reactant only as matrix products on random matrices, without the operations
  around them, and guessed that the earlier trial was a padded variant without symmetry. Both are replaced:
  the DFT in bands of rings with the east-west symmetry (`dft_bands` of `SpeedyTransformsReactantExt`) is now
  a whole Fourier stage on CUDA.jl in the probe, checked against the FFTs and timed alone and in a time step
  next to the other two. Consequences: the DFT in bands becomes phase 1 (it was a candidate for high
  resolution only), the Fourier sums move to phase 3, and the section on the earlier trial is rewritten.
- 2026-12-14, after review of the second draft:

  > delay phase 3 for now, we first only concentrate on the DFT. Make a completely seperate plan for the Fourier sums for low resolution for later.
  >
  > In the end we also want an addtional comparison benchmark with CUDA.jl: compare matrix transform (when possible due to memoery), DFT and cuFFT with Grpahs.

  The phase for the Fourier sums is taken out of this plan and is now a plan of its own,
  [`2026-12-14-gpu-fourier-sums.md`](2026-12-14-gpu-fourier-sums.md), not to be started before this one is
  done. The remaining phases are renumbered (high resolution 3, smaller items 4). New phase 5: a comparison
  benchmark on CUDA.jl of the `MatrixSpectralTransform`, the DFT in bands and cuFFT in graphs. The open
  question whether phase 1 is the DFT in bands is settled by this review and removed.
- 2026-12-14, sign-off:

  > okay go for it

  in answer to "Is the main plan signed off as it stands, and may I submit the H100 job for phase 0?".
  Changes while carrying it out:
  - Phase 0 runs as one job from a frozen copy of the base revision. Its item 3 (paired FFTs in a time step,
    with and without zero-stuffing) is moved to the start of phase 3, which it decides; the job times the
    paired FFTs as a stage alone instead. The time steps run all resolutions of a Fourier stage in one process.
  - Phase 1 is started while the job waits in the queue. The gate of phase 0 still applies before the
    defaults are set.
- 2026-12-14, during phase 1:

  > Please try that the Reactant version and the non-Reactant version share some of the code, similar to how we've done that for the Legendre code

  The first version of phase 1 had its own matrices for the kernels and left Reactant's as they were. Now as
  for the Legendre bands: `fourier_band_matrices` in `src/fourier_bands.jl` builds the bands and one matrix
  per band for every architecture, a `FourierBands` holds them with a `workspace` per architecture (index
  tables and scratch memory of the kernels; on Reactant its rotations). Reactant therefore changes too: it
  uses the same matrix for both directions (it had one for each, so the memory of its DFT matrices halves),
  with the solid angles and the weights of the other half of the spectrum in its elementwise rotations
  instead of in the matrices. Its transform tests and a timing before and after are added to the
  verification of phase 1.
- 2026-12-14, on the status after the first H100 run of the implemented code:

  > 1) are you sure the +1%/+2% aren't just measuring noise? You can time it properly and then we see. Which version do we use currently actually?
  > 2) Use it at every resolution currently

  1: the working tree has one matrix per band for both directions on Reactant. Its time step on the H100 was
  1.0, 2.4 and 2.0 % longer than before at T128, T256 and T512, each from one compilation. A job with three
  variants (before; one matrix; the shared matrices plus a copy for the other direction on Reactant), each
  compiled in four separate processes in turn, decides whether that is noise (job 4017111).
  2: phase 2 is decided without a threshold: `WhichTransform` chooses the `SpectralTransform` at every
  resolution wherever its Fourier transform is the DFT by default (CUDA). Where it is FFTs (AMDGPU, Metal) the
  `MatrixSpectralTransform` stays the default up to T100.
- 2026-12-15, the timing of job 4017111: with one matrix for both directions Reactant is 2.3 % slower per time
  step at T256 and 0.7 % at T128 on the H100, in four and two separate compilations that differ by 0.3 % at
  most. It is not noise. Reactant therefore keeps a copy of the matrices for the other direction: its speed
  and memory are those of before, and the bands, the matrices and their construction are still shared.
- 2026-12-15, on the working tree with the suite of phase 5:

  > The benchmark202 isn't needed, we'll do a seperate verificaiotn/benchmark of the different comparisons.

  Phase 5 is dropped. The suite `benchmark202` and the transforms `:dft` and `:fft` of `build_model` are
  removed from `SpeedyWeather/benchmark/` again, and its section from the stored record of `gpu-nvidia`. What
  it measured on the H100 on 2026-12-14 stays in the progress file as a measurement. The comparison of the
  matrix transform, the DFT and cuFFT in graphs is done separately by the user.
- 2026-12-15, on `MATRIX_TRANSFORM_MAX_TRUNCATION = 100` in `SpeedyWeather/src/dynamics/spectral_grid.jl`:

  > Why is the highest truncation cutoff still 100?

  The cutoff had only stayed for the GPU backends whose `SpectralTransform` still has FFTs (AMDGPU, Metal),
  which was a reading of "Use it at every resolution currently" that the user did not intend. It is removed:
  `WhichTransform` returns the `SpectralTransform` at every resolution on every architecture and the
  constant is gone. The stored benchmarks of those backends do not speak for the cutoff either: on the AMD
  GPU the two transforms are within 4 % of each other up to T86, on the Apple M3 the matrix transform is
  ahead only at T64 (82 against 66 simulated years per day) and behind at T32, T43 and T86. Both records are
  of the default path there, FFTs without graphs: the one of `gpu-amd` is from 2026-12-04, before the suite
  could force HIP graphs on (`gpu_graphs` of the `BenchmarkSuite`, 2026-12-07), whatever its header says.
- 2026-12-15:

  > Do all changes directly here in the repo

  All changes of this plan are in the working tree of the repository. The work directory outside of it holds
  only probes, frozen copies of the tree for cluster jobs, environments and logs.
- 2026-12-15, after the commit of phases 1 and 2 (`0a889f94`):

  > okay, now address the still outstanding phases of the plan

  Phases 3 and 4, in this order: the four-point symmetry for the DFT in bands (kernels, then Reactant), the
  default truncation of the DFT with it, the gate of the paired FFTs, the two items of phase 4 as probes
  before any code, then the documentation of phase 6. See the sections of the phases for what was decided.
- 2026-12-15, while phase 3 was measured, on the accuracy of the zonal mean of the DFT (#1478, `dft_shift`):

  > We have a potential fix for this in another branch. Defer accuracy for now

  Nothing is changed for it; what was measured before is in the progress file.
- 2026-12-15, after Reactant's port to the four-point symmetry had been taken out of the working tree until
  its timing:

  > why are you dropping Reactant four-point?

  It is back in (2 % faster per time step at T256 and 8 % at T512 on the H100), and the east-west layout is
  removed from the shared code.
- 2026-12-15, on the table of the defaults in `docs/src/speedytransforms.md`:

  > use the same number of bands with Metal and AMDGPU

  The DFT in bands is the default on all GPU backends with the number of bands of CUDA (`gpu_dft_bands`).
- 2026-12-15, asked whether that also holds for the Legendre bands, whose default with AMDGPU was 0:

  > Yes AMDGPU should match the Legendre bands as well

  `default_legendre_bands` with AMDGPU is that of CUDA and Metal (bands from T128 on).
- 2026-12-15, on the second copy of the DFT matrices that Reactant kept for the transform from spectral to grid
  (0.7 % of a time step at T128 and 2.3 % at T256 with the east-west symmetry, job 4017111):

  > is the difference for the two matrices with Reactant really just 0.7% or 2.3%?

  > drop the second copy and re-time it on the H100

  Reactant uses the one matrix of a band in both directions, as the kernels do, and its DFT matrices take half
  the memory (2.2 GB instead of 4.5 GB at T1024). Job 4032985 times it against the two copies with the
  four-point symmetry; the result goes into the progress file.
- 2026-12-15, on the open points after the commit of phases 3 and 4 (`c8c22673`; the slower
  `ShallowWaterModel`, the defaults with Metal and AMDGPU that have not run there, the merge with #1478, the
  line in `CHANGELOG.md`, the plan files):

  > 1) It's okay that the ShallowWater is slighlty slower.
  > 2) Mark this as a still to-do
  > 3) why will it conflict
  > 4) mark this as a todo
  > 5) we commited it now

  The slower `ShallowWaterModel` at T86 is accepted. The section "To do" is new. The plans are committed
  (`c6234d19`).
- 2026-12-14: the suite of phase 5 (`benchmark202`, transforms `:dft` and `:fft`) is added to the benchmark
  suite ahead of phases 3 and 4, as it only needs phase 1, and was run once on the A40 at low resolution. Its
  run on the H100 with the whole suite is still phase 5.

## Problem description

On the GPU architectures (`GPU()` with CUDA, AMDGPU or Metal) the Fourier stage of the `SpectralTransform`,
the step between the grid points and the Fourier coefficients of every latitude ring, is one FFT per ring and
hemisphere. On CUDA these FFTs are replayed from a CUDA graph. Since the Legendre stage runs in bands of
orders (#1450) the Fourier stage is most of the transform: 85 % at T512 and 76 % at T1024 with 73 columns on
an H100 (`2026-12-01-banded-legendre-gpu.md`).

On Reactant the Fourier stage is a truncated discrete Fourier transform (DFT) as batched matrix products in
bands of rings. A brief trial of it on CUDA.jl did not find it faster than cuFFT in graphs; its code is no
longer in any branch. Breeze.jl#1328 (a hydrostatic spectral core on top of SpeedyTransforms) brings its own
transform with a third Fourier stage, a truncated DFT as direct sums in one kernel, and reports that a model
step with it is 1.2 to 2 times faster than with ours. Its authors propose six changes to SpeedyTransforms.
This plan answers three questions:

1. How do the three Fourier stages compare on CUDA.jl: cuFFT in graphs, the DFT in bands as on Reactant, and
   the Fourier sums of Breeze?
2. Which of the six suggestions hold for our transform and our models, and why did the DFT look no faster in
   the earlier trial?
3. What do we change, in which order, and what has to be measured first?

The answer to 3 in this plan is the DFT in bands. The Fourier sums are compared here because the comparison
decides between them, but their implementation is the subject of the separate plan.

Terms used below: a *column* is one layer of one variable, and a transform call transforms K columns at once
(a `PrimitiveWetModel` with 8 layers: 73 from the grid, 33 and 18 to the grid per time step; with 24 layers
217, 97 and 50; Breeze with 49 layers up to 392). A *round trip* is one call in each direction.

## Background

### The Fourier stage today: cuFFT in CUDA graphs

`_fourier_batched!` (`SpeedyTransforms/src/fourier.jl`, `gpu_graphs_common.jl`, `SpeedyTransformsCUDAExt.jl`),
per direction and hemisphere: one kernel gathers all rings into a packed buffer, one real FFT per ring runs on
its block of that buffer (points × columns), one kernel scatters the result into the scratch memory
`(frequency, column, ring)`. That is 2 × `nlat_half` FFTs and 4 kernels per direction, each FFT of a ring
length that is not a power of two is several cuFFT kernels, and every inverse FFT first copies its input
(`mul!` of a complex-to-real plan in CUDA.jl's cuFFT wrapper, because cuFFT overwrites it). The whole sequence
is recorded once per buffer set and replayed as a CUDA graph. The graph removes the cost of launching from the
host; the nodes still run one after the other.

The stage therefore has a cost that does not depend on the number of columns. Measured for one column (A40,
round trip, table below): 0.32 ms at T32, 0.74 ms at T64, 1.7 ms at T128, 4.4 ms at T256 and 10.7 ms at T512,
that is 3 to 7 µs per FFT. With 73 columns it is only 1.1 to 1.6 times that. The H100 numbers of
`2026-12-01-banded-legendre-gpu.md` say the same: at T128 a round trip of one column takes 1.6 ms, of which
the Legendre stages are 0.05 ms.

At the base revision a model does not use this transform on GPUs up to T100 but the
`MatrixSpectralTransform` (`WhichTransform`), because of this cost.

### The DFT in bands of rings, as on Reactant

`bands_fourier_forward` and `bands_fourier_inverse` of `SpeedyTransformsReactantExt.jl` (keyword `dft_bands`,
only allowed on Reactant today). Only the orders m < `mmax` of a ring are needed, so the transform of a ring
is a small dense matrix, and two properties make the matrices small:

- **East-west symmetry.** The points p and n + 1 - p of a ring with n points are at λ = c ± μ. The sum of
  the two only needs cosines and their difference only sines, so a ring has two matrices (orders × n/2) in
  place of one of (2 orders × n).
- **Bands.** Consecutive rings are grouped into bands, each padded only to its own longest ring and highest
  order: one batched matrix product per band and direction, batched over the rings and cosines/sines. The
  default is 1 band up to T128, 4 up to T512 and 16 above (`DEFAULT_BANDS`).

On Reactant the operations around the products (index gathers, sums and differences, the rotation by
exp(∓imc), concatenations) are array operations that XLA fuses into its graph, and the solid angles and the
longitude offsets are folded into the matrices. #1450 brought the same idea for the Legendre stage to the GPU
architectures: one kernel gathers the operands of all bands into scratch memory, one
`NNlib.batched_mul!` (cuBLAS) per band, one kernel scatters (`legendre_bands.jl`).

### What Breeze.jl#1328 does

`BatchedSpectralTransform` (813 lines) is our transform factored the same way, with the same polynomials,
weights and truncation of the orders per ring, and agrees with ours to 2e-13 in Float64. Its Fourier stage is
different:

- **Fourier sums** (`:dft`, used up to about T170): the truncated DFT of every ring is evaluated directly, one
  thread per (ring, order, column) from the grid and one per (grid point, column) to the grid. One kernel
  launch for all rings and columns, no plans, no graph, no matrices: the only table is `exp(2πi t / nlon)` per
  ring. Rings with a multiple of four points use a *folded* sum: the four points ±λ and π ± λ share their
  cosine and sine up to signs, so a sum has a quarter of the terms. Only the orders that the Legendre stage
  keeps on a ring are computed.
- **Paired FFTs** (`:fft`, above): the northern and the southern ring of a latitude are one complex sequence,
  north + i south, transformed in place with one complex FFT, with one gather and one scatter kernel for all
  rings. A ring of n points is transformed with the plan of a ring of 2ᵏn points where the grid has one (its
  points at every 2ᵏ-th place among zeros, exact), which halves the number of plans again on the octahedral
  grid.
- `:auto` picks by a cost model fitted on an H100 (sums ∝ columns × truncation³; plans: a cost per launch plus
  a small cost per column).

Their measurements (H100, Float32, 49 layers, moist model, ms per model step; "T63" there is our T64):

| Transform used by the model | T63 | T127 | T255 |
| --- | --- | --- | --- |
| Breeze batched transform | 9.6 | 28.8 | 112 |
| SpeedyTransforms 1.0.2 | 18.5 | 53.6 | 212 |
| #1450, default bands | 19.1 | 54.6 | 135 |
| #1450, `legendre_bands = 1` | 18.5 | 48.8 | 138 |

GPU time per step, Breeze → #1450: Legendre 1.3 → 1.3, 6.8 → 4.8 and 45 → 18 ms (ours is faster since
#1450); FFT kernels 2.1 → 7.7 (140 → 2496 kernels), 8.6 → 18.6 and 28 → 44 ms; gather, scatter and sums
0.3 → 1.9, 2.7 → 6.6 and 11 → 25 ms; device copies 0.1 → 1.7, 0.2 → 4.0 and 0.5 → 9.1 ms. A Breeze step
replays five graphs in each direction; a step of our `PrimitiveWetModel` calls three transforms.

### Three-way comparison on an A40

`dev/probe_three_way.jl` in `/p/tmp/maxgelbr/code/claude_dft_kernel_2026-12-14/` (logs
`logs/three-a40-t*.log`), on the A40 of login02, CUDA.jl 6.4.1, NNlib 0.9.61, Float32, octahedral Gaussian
grid, the code of the base revision. Each variant is a whole Fourier stage between the grid points and the
scratch memory of the Legendre stage, a drop-in for `_fourier_batched!`, and is checked against the FFTs of
today in both directions on the orders the Legendre stage keeps:

- *cuFFT in graphs*: `_fourier!` as it is.
- *DFT in bands*: the DFT of Reactant on CUDA.jl (`dev/fourier_dft.jl`), written as #1450 wrote the Legendre
  bands. From the grid: one kernel writes the sums and differences of the east-west pairs of all bands into
  scratch memory, one `NNlib.batched_mul!` per band, one kernel rotates by exp(-imc) and writes the scratch
  memory of the Legendre stage; to the grid the same in reverse. Two kernel launches plus one product per
  band and direction. The matrices are those of Reactant without the solid angles and longitude offsets,
  which stay in the Legendre stage here. "As on Reactant" is with Reactant's default number of bands.
- *Fourier sums*: the kernels of Breeze, rewritten for our scratch memory, one launch per hemisphere
  (`dev/fourier_sums.jl`). *Folded* is what Breeze uses on our grids (every ring of all nine grid types of
  RingGrids has a multiple of four points); *plain* is its fallback.
- For reference, *paired FFTs* (Breeze's stage for high resolution: north + i south, in place, in a CUDA
  graph, without its sharing of plans; from the first probe, `logs/probe-a40-t*.log`) and the *DFT in bands
  with the four-point symmetry* (the folding of Breeze applied to the matrices: even and odd orders apart,
  four matrices of (orders/2 × n/4) per ring, half the memory and half the arithmetic).

Largest error against the FFTs relative to the largest value, T32 to T512: 4e-7 to 1.7e-6 (DFT in bands),
2e-7 to 1.1e-6 (with the four-point symmetry), 3e-7 to 1.2e-6 (folded sums), 7e-7 to 2.8e-6 (plain sums).

Round trip of the Fourier stage [ms]. In bold the fastest of the three; in brackets the number of bands:

| | Columns | cuFFT in graphs (today) | DFT in bands, as on Reactant | DFT in bands, best number of bands | Fourier sums, folded (Breeze) | Fourier sums, plain | Paired FFTs | DFT in bands, four-point symmetry |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| T32 | 1 | 0.319 | 0.052 (1) | 0.052 (1) | **0.032** | 0.033 | 0.139 | 0.053 (1) |
| T32 | 18 | 0.336 | 0.063 (1) | 0.063 (1) | **0.034** | 0.036 | 0.151 | 0.068 (1) |
| T32 | 33 | 0.343 | 0.063 (1) | 0.063 (1) | **0.034** | 0.048 | 0.152 | 0.069 (1) |
| T32 | 73 | 0.354 | 0.079 (1) | 0.079 (1) | **0.040** | 0.065 | 0.156 | 0.082 (1) |
| T64 | 1 | 0.735 | 0.050 (1) | 0.050 (1) | **0.044** | 0.052 | 0.309 | 0.049 (1) |
| T64 | 18 | 0.787 | 0.095 (1) | 0.095 (1) | **0.058** | 0.114 | 0.334 | 0.090 (1) |
| T64 | 33 | 0.828 | 0.101 (1) | 0.101 (1) | **0.073** | 0.149 | 0.350 | 0.098 (1) |
| T64 | 73 | 0.941 | 0.155 (1) | 0.155 (1) | **0.132** | 0.295 | 0.411 | 0.165 (1) |
| T64 | 217 | 1.141 | 0.337 (1) | 0.337 (1) | **0.289** | 0.764 | 0.548 | 0.392 (2) |
| T64 | 392 | 1.351 | 0.567 (1) | 0.550 (4) | **0.478** | 1.330 | 0.710 | 0.634 (4) |
| T128 | 1 | 1.699 | 0.122 (1) | 0.111 (2) | **0.073** | 0.099 | 0.680 | 0.086 (1) |
| T128 | 18 | 2.044 | **0.226** (1) | 0.226 (1) | 0.236 | 0.630 | 0.837 | 0.190 (1) |
| T128 | 33 | 2.138 | **0.282** (1) | 0.282 (1) | 0.364 | 1.022 | 0.892 | 0.250 (1) |
| T128 | 73 | 2.326 | **0.516** (1) | 0.489 (2) | 0.698 | 2.127 | 1.018 | 0.482 (2) |
| T128 | 217 | 3.004 | **1.237** (1) | 1.144 (2) | 1.909 | 6.055 | 1.513 | 1.167 (4) |
| T128 | 392 | 3.864 | **2.121** (1) | 1.841 (8) | 3.425 | 10.80 | 2.118 | 1.939 (8) |
| T256 | 1 | 4.436 | 0.406 (4) | 0.406 (4) | **0.161** | 0.393 | 1.757 | 0.262 (4) |
| T256 | 18 | 4.993 | **0.973** (4) | 0.973 (4) | 1.492 | 4.889 | 2.080 | 0.697 (4) |
| T256 | 33 | 5.251 | **1.142** (4) | 1.142 (4) | 2.626 | 8.717 | 2.234 | 0.904 (4) |
| T256 | 73 | 5.969 | **2.095** (4) | 2.095 (4) | 5.599 | 18.99 | 2.751 | 1.684 (4) |
| T256 | 217 | 8.834 | **4.886** (4) | 4.732 (8) | 16.41 | 55.91 | 4.707 | 4.166 (8) |
| T256 | 392 | 12.32 | **8.408** (4) | 7.927 (16) | 29.27 | 100.7 | 7.159 | 7.043 (16) |
| T512 | 1 | 10.65 | 2.682 (4) | 2.300 (16) | **0.868** | 2.730 | 4.258 | 1.291 (16) |
| T512 | 73 | 16.71 | **12.38** (4) | 11.40 (16) | 48.22 | 170.6 | 8.930 | 8.082 (16) |
| T512 | 217 | 28.82 | **28.53** (4) | 26.39 (16) | 142.7 | 505.6 | 18.70 | 19.77 (16) |

For comparison, the two Legendre stages of today together take 0.036 (T32), 0.090 (T64), 0.40 (T128), 1.6
(T256) and 7.8 ms (T512) with 73 columns on the same GPU.

What the table says, for the 18 to 73 columns of a model with 8 layers unless noted:

- **cuFFT in graphs is the slowest of the three up to T256.** It is bound by its number of nodes: one column
  costs 64 to 90 % of 73 columns.
- **The DFT in bands as on Reactant is 4.5 to 5.4 times faster than cuFFT in graphs at T32, 6 to 8 times at
  T64, 4.5 to 9 times at T128 and 2.9 to 5.1 times at T256.** At T512 it is 1.35 times faster with 73 columns
  and level with 217. With 217 and 392 columns it is still 1.8 to 3.4 times faster at T64 and T128 and 1.5 to
  1.8 times at T256.
- **The folded sums of Breeze are the fastest at T32 and T64, the DFT in bands from T128 on.** The sums are
  about 1.9 times faster than the DFT in bands at T32 and 1.2 to 1.6 times at T64, in absolute terms 0.02 to
  0.04 ms per round trip. At T128 the two are level with 18 columns and the DFT in bands is 1.3 times faster
  with 33 and 73. At T256 it is 1.5 to 2.7 times faster and at T512 4 to 5 times. The sums cost columns ×
  truncation³ with a larger constant than the products of cuBLAS: at T256 with 73 columns they are level with
  cuFFT in graphs and at T512 three times slower than it.
- **The operations around the products are a third of the DFT in bands**, not most of it: the two kernels
  take 16 to 36 % of the stage at T128 and T256 with 18 to 73 columns, 24 % at T512, and about half with 392
  columns. Its launches are few (two kernels and one product per band and direction).
- **Reactant's default number of bands is close to the best here**: within 9 % with up to 73 columns at every
  truncation (15 % with 392 columns at T128).
- **One copy of the matrices is enough.** With `batched_transpose` of the forward matrices in place of a
  second copy for the inverse the stage takes the same time to within 5 %. One copy is 20 MB at T128, 87 MB at T256
  and 684 MB at T512 (566 MB in 16 bands).
- **The four-point symmetry adds 1.1 to 1.2 times at T128, 1.2 to 1.4 times at T256 and 1.5 times at T512**
  to the DFT in bands, with half the memory. Below T128 it changes nothing, the stage is bound by its
  launches there.
- **Paired FFTs** are 1.9 to 2.5 times faster than cuFFT in graphs at every truncation, but slower than the
  DFT in bands up to T256 with 73 columns (2.8 against 2.1 ms). They are level with it at T128 with 392 and at
  T256 with 217 columns, and ahead with 392 columns at T256 (1.2 times) and at T512 (1.4 times with 73 columns,
  1.5 times with 217). At T512 they are level with the DFT with the four-point symmetry (8.9 against 8.1 ms
  with 73 columns, 18.7 against 19.8 ms with 217). They need no matrices.
- **The products of cuBLAS cannot be replayed from a CUDA graph** with CUDA.jl 6.4.1: the capture succeeds but
  the launch fails ("graph with unfreed allocation"), cuBLAS allocates inside the captured region. The stage
  does not need a graph.

An A40 is about three times slower than an H100 where the arithmetic counts (the Legendre stage in bands at
T256 with 73 columns: 0.8 against 0.26 ms per direction) and equally fast where the number of nodes counts
(the FFT stage of today at T256 with 73 columns: 6.0 against 5.0 ms). On an H100 both DFTs should therefore
gain on the FFTs and the crossovers move to higher truncations. **These are expectations: nothing in this plan
was measured on an H100.**

### The earlier trial of the DFT on CUDA.jl

The trial is not on record (no script, log or note in `docs/dev` or the work directories of October to
December), so what it measured cannot be checked. Against it stands the measurement above: the same DFT, as a
whole stage with the same matrices and number of bands as on Reactant, is 3 to 9 times faster than cuFFT in
graphs from T64 to T256 on the A40.

What decides is how the operations around the products are written. On Reactant they are array operations
(index gathers, `cat`, broadcasts, slices) that XLA fuses. On CUDA.jl every one of them is a kernel launch and
an allocation of its own, over operands padded to the longest ring of the band. `dev/fourier_dft_eager.jl` is
the same DFT written that way, about a dozen array operations per band and direction around the same product
with the same matrices (a reconstruction of what a direct port of the Reactant functions does; it is not the
code of the earlier trial). Round trip [ms] (`logs/eager-a40-t*.log`):

| | Columns | cuFFT in graphs (today) | DFT in bands, kernels and scratch memory | DFT in bands, array operations |
| --- | --- | --- | --- | --- |
| T64 | 18 | 0.786 | 0.096 | 1.590 |
| T64 | 73 | 0.939 | 0.154 | 5.655 |
| T128 | 18 | 2.042 | 0.226 | 5.460 |
| T128 | 73 | 2.331 | 0.517 | 20.94 |
| T256 | 18 | 4.994 | 0.972 | 16.03 |
| T256 | 73 | 5.975 | 2.090 | 60.77 |

Written as array operations the DFT is 2 to 10 times slower than cuFFT in graphs; with kernels and scratch
memory it is 3 to 9 times faster. The implementation spans a factor of 16 to 40, and "not faster" lies inside
that range.

Where the time of the array version goes, from the grid at T128 with 73 columns (`dev/profile_eager.jl`): 8.6 ms,
of which the product is 0.16 ms. The `cat` of the sums and differences takes 3.6 ms, the two index gathers
1.8 ms, the two slices of the result 1.3 ms, the zero row for the padding 0.8 ms and the two writes into the
scratch memory 0.7 ms. A more careful array version would be faster than this one, but any one of the
gathers, the slices or the `cat` costs more than the whole stage with kernels (0.25 ms), and the two gathers
together more than the FFTs (1.0 ms).

The estimate in `2026-10-16-reactant-spectral-transform.md` ("Out of scope": no gain up to T64, 1.5 times at
T86, 1.1 times above T100) was too low for another reason. It counted the time of the cuFFT kernels ("cuFFT
and Legendre are ~2 ms each of 10.5 ms GPU time per step at T255"), while the wall time of the stage is set
by its number of graph nodes: on the H100 the Fourier stage is 5.0 of the 5.6 ms of a round trip at T256 with
73 columns (`2026-12-01-banded-legendre-gpu.md`).

Is it different in Breeze? Not because of how Breeze calls the transform: it transforms up to 392 columns per
call, we 18 to 73 with 8 layers, and both DFTs cost in proportion to the columns while FFTs in graphs hardly
depend on them, so our column counts favour the DFTs more than theirs do. It is different because its sums
are one kernel that reads the grid and writes the scratch memory, with nothing around it. The DFT in bands
written the same way is as fast at T128 and faster above.

### The six suggestions, assessed

| # | Suggestion | Assessment | Where in this plan |
| --- | --- | --- | --- |
| 1 | Truncated DFT as a KernelAbstractions kernel on CUDA, default up to about T170 | **Confirmed against cuFFT in graphs**: the folded sums are 7 to 14 times faster at T32 and T64, 3 to 9 times at T128 and 1.1 to 3.4 times at T256. **But the DFT in bands of Reactant is as fast or faster from T128 on** (1.3 times at T128 with 33 and 73 columns, 1.5 to 2.7 times at T256) and only 0.02 to 0.04 ms per round trip behind at T32 and T64 | Phase 1; the sums in the separate plan |
| 2 | FFTs at high truncation: north + i south as one complex FFT, in place in the gather buffer, plans shared between rings | **Confirmed** for pairing and in place: 1.9 to 2.5 times faster than today from T32 to T512 with up to 73 columns. Ahead of the DFT in bands only at T512 and with 392 columns at T256. Sharing of plans was not probed; on the octahedral grid no two rings have the same length, so it needs their zero-stuffing to 2ᵏn | Phase 3 |
| 3 | Legendre kernels without bands: work groups along the first index instead of 16 × 16 (1.3 to 1.8 times), skip `conj(lon_offsets)`, which is 1 on octahedral Gaussian grids (1.4 times) | **Not reproduced** for the work group: within ±10 % at T32 and T64 with 1 to 392 columns on the A40, the inverse kernel slightly slower. `lon_offsets` not probed. Only matters without bands, that is below T128 | Phase 4 |
| 4 | Plans for a varying number of columns; document `nlayers` as the maximum number of columns | Plans are already made on first use on GPUs (`ensure_batched_plans!`); one graph cache per number of columns remains. Neither DFT has plans or graphs. The documentation of `nlayers` is worth doing | Phases 1 and 6 |
| 5 | Export the per-harmonic bodies of `divergence!`, `curl!`, `∇!`, `UV_from_vordiv!` as inline functions for fused kernels downstream | An API change for downstream packages, no performance change for our models. Not part of this plan | Open questions |
| 6 | Public accessors for gradients, solid angles, ring tables, `mmax_truncation` | As 5 | Open questions |

### What it means for a time step

Measured with `dev/time_step_sums.jl` (logs `logs/step-a40-*.log`): the `PrimitiveWetModel` on the A40 with
the Fourier stage of the `SpectralTransform` replaced (the two `_fourier_batched!` methods of
`SpeedyTransformsCUDAExt` overridden in the script) by the DFT in bands with Reactant's default number of
bands, by the folded sums, or by the DFT in bands with the four-point symmetry. Short rollouts as in the
benchmark suite (a warm-up, then the median of three runs of `n_timesteps` steps).

Time step [ms], all runs finite. "Default" marks the transform a model uses today:

| | Layers | `MatrixSpectralTransform` | cuFFT in graphs | DFT in bands, as on Reactant | Fourier sums, folded (Breeze) | DFT in bands, four-point symmetry |
| --- | --- | --- | --- | --- | --- | --- |
| T32 | 8 | 1.109 (default) | | 1.057 | **1.018** | not run |
| T64 | 8 | 1.893 (default) | 1.968 | 1.226 | **1.125** | 1.168 |
| T128 | 8 | | 4.725 (default) | **1.808** | 1.955 | 1.749 |
| T128 | 24 | | 7.201 (default) | **4.293** | 4.879 | 4.294 |
| T256 | 8 | | 12.70 (default) | **6.363** | 9.225 | 5.901 |

Against the default of today:

| | Layers | DFT in bands, as on Reactant | Fourier sums, folded (Breeze) | DFT in bands, four-point symmetry |
| --- | --- | --- | --- | --- |
| T32 | 8 | 1.05 times faster | 1.09 times faster | |
| T64 | 8 | 1.54 times faster | 1.68 times faster | 1.62 times faster |
| T128 | 8 | 2.61 times faster | 2.42 times faster | 2.70 times faster |
| T128 | 24 | 1.68 times faster | 1.48 times faster | 1.68 times faster |
| T256 | 8 | 2.00 times faster | 1.38 times faster | 2.15 times faster |

- At T128 with 8 layers the time step is 2.6 times faster with the DFT in bands (348 → 909 simulated years
  per day on the A40; the H100 reaches 434 with the code of today) and 2.4 times with the folded sums. By the
  probe 3.4 of its 4.7 ms were the Fourier stage of its three calls; the DFT in bands takes 0.5 ms for them
  and the sums 0.7 ms.
- At T256 with 8 layers the DFT in bands halves the time step (65 → 129 simulated years per day), the sums
  gain 1.4 times: their call with 73 columns is only level with its FFTs.
- With 24 layers (217, 97 and 50 columns) at T128: 1.7 times with the DFT in bands, 1.5 times with the sums.
- At T32 and T64 either DFT makes the `SpectralTransform` faster than the `MatrixSpectralTransform`, the
  default there today: 1.5 to 1.7 times at T64, 5 to 9 % at T32. The sums are 4 % (T32) and 9 % (T64) ahead
  of the DFT in bands, which is the size of the spread between the runs there (at T64 the three runs of a
  configuration differ by 15 to 23 %).
- The four-point symmetry adds 3 % at T128 and 8 % at T256 with 8 layers to the DFT in bands, and nothing
  with 24 layers at T128.
- The stage timings predict the time steps. At T256 with 8 layers: 12.70 ms less the 8.4 ms of the three
  calls of the FFT stage plus the 2.1 ms of the DFT in bands is 6.4 ms, as measured.

Estimates for the H100 from the stored `gpu-nvidia` benchmarks and the transform timings of
`2026-12-01-banded-legendre-gpu.md`, to be replaced by measurements in phase 0: the Fourier stage is 2.5 to 3
of the 3.8 ms of a time step at T128 with 8 layers and about 7 of 9.2 ms at T256. If the DFT in bands took
the same share of the FFT stage there as on the A40 (a sixth at T128, a quarter at T256), the time step would
be about 1.5 ms at T128 and 4 ms at T256, against 0.78 and 2.4 ms on Reactant. The arithmetic of the DFT is
faster on an H100 and the FFT stage is not, so the share should be smaller there.

### Phase 0: the same on an H100

Slurm job 4009125 on 2026-12-14 (56 minutes, `logs/h100/` in the work directory), from a frozen copy of the
base revision, with the scripts of the A40 probes: `probe_three_way.jl`, `probe_fourier_stage.jl` (paired
FFTs) and `time_step_sums.jl` (the Fourier stage replaced in the script). CUDA.jl 6.4.1, Float32, octahedral
Gaussian grid. Every variant agrees with the FFTs, at most 3.8e-6 relative to the largest value.

Round trip of the Fourier stage [ms]. In bold the fastest of the three; in brackets the number of bands. At
T1024 the DFT was run with one copy of its matrices only:

| | Columns | cuFFT in graphs (today) | DFT in bands, as on Reactant | DFT in bands, best number of bands | Fourier sums, folded (Breeze) | Fourier sums, plain | Paired FFTs | DFT in bands, four-point symmetry |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| T64 | 1 | 0.685 | 0.051 (1) | 0.051 (1) | **0.041** | 0.058 |  | 0.049 (1) |
| T64 | 18 | 0.743 | 0.055 (1) | 0.055 (1) | **0.046** | 0.088 |  | 0.052 (1) |
| T64 | 33 | 0.758 | 0.061 (1) | 0.060 (1) | **0.055** | 0.120 |  | 0.056 (1) |
| T64 | 73 | 0.785 | **0.072** (1) | 0.071 (1) | 0.083 | 0.200 |  | 0.063 (1) |
| T64 | 217 | 0.870 | **0.107** (1) | 0.107 (1) | 0.167 | 0.449 |  | 0.105 (1) |
| T64 | 392 | 1.046 | **0.180** (1) | 0.180 (1) | 0.273 | 0.761 |  | 0.179 (1) |
| T128 | 1 | 1.560 | **0.049** (1) | 0.049 (1) | 0.064 | 0.105 | 0.576 | 0.044 (1) |
| T128 | 18 | 1.708 | **0.090** (1) | 0.090 (1) | 0.140 | 0.387 | 0.640 | 0.070 (1) |
| T128 | 33 | 1.760 | **0.127** (1) | 0.127 (1) | 0.228 | 0.604 | 0.656 | 0.096 (1) |
| T128 | 73 | 1.920 | **0.187** (1) | 0.187 (1) | 0.403 | 1.225 | 0.759 | 0.152 (1) |
| T128 | 217 | 2.403 | **0.425** (1) | 0.388 (2) | 1.075 | 3.424 | 0.908 | 0.346 (2) |
| T128 | 392 | 2.782 | **0.748** (1) | 0.639 (4) | 1.876 | 6.086 | 1.069 | 0.585 (4) |
| T256 | 1 | 3.576 | 0.180 (4) | 0.179 (4) | **0.125** | 0.269 | 1.314 | 0.137 (4) |
| T256 | 18 | 4.241 | **0.280** (4) | 0.280 (4) | 0.871 | 2.836 | 1.662 | 0.215 (4) |
| T256 | 33 | 4.612 | **0.481** (4) | 0.474 (4) | 1.479 | 4.979 | 1.755 | 0.342 (4) |
| T256 | 73 | 5.054 | **0.738** (4) | 0.738 (4) | 3.116 | 10.70 | 1.913 | 0.548 (4) |
| T256 | 217 | 6.290 | **1.641** (4) | 1.613 (8) | 9.006 | 31.27 | 2.396 | 1.275 (4) |
| T256 | 392 | 7.797 | **2.913** (4) | 2.771 (8) | 16.14 | 56.22 | 3.031 | 2.160 (8) |
| T512 | 1 | 8.444 | 0.895 (4) | 0.631 (8) | **0.540** | 1.542 | 3.117 | 0.461 (8) |
| T512 | 18 | 10.88 | **1.561** (4) | 1.305 (8) | 6.732 | 23.72 |  | 0.918 (4) |
| T512 | 33 | 11.48 | **2.537** (4) | 2.274 (8) | 12.13 | 43.22 |  | 1.489 (8) |
| T512 | 73 | 12.90 | **3.860** (4) | 3.645 (16) | 26.53 | 95.06 | 4.788 | 2.419 (8) |
| T512 | 217 | 17.93 | **9.255** (4) | 8.510 (16) | 78.35 | 281.5 | 6.800 | 5.711 (16) |
| T1024 | 1 | 21.65 | 5.356 (16) | 5.356 (16) | **3.276** | 11.57 | 9.202 | 2.912 (16) |
| T1024 | 73 | 33.52 | **22.56** (16) | 22.56 (16) | 223.4 | 814.5 | 13.44 | 13.26 (16) |
| T1024 | 217 | 54.54 | **52.44** (16) | 52.44 (16) | 663.4 | 2416.1 |  | 32.40 (16) |

Time step of the `PrimitiveWetModel` [ms] (median of five runs, all finite). The default of today is the
`MatrixSpectralTransform` up to T100 and cuFFT in graphs above:

| | Layers | `MatrixSpectralTransform` | cuFFT in graphs | DFT in bands | DFT in bands, four-point symmetry | DFT in bands against cuFFT in graphs | against the default of today |
| --- | --- | --- | --- | --- | --- | --- | --- |
| T32 | 8 | 0.871 | 0.949 | 0.918 | 0.863 | 1.03 times faster | 0.95 times faster |
| T64 | 8 | 1.060 | 1.745 | 0.886 | 0.870 | 1.97 times faster | 1.20 times faster |
| T128 | 8 | 6.873 | 3.745 | 0.974 | 0.934 | 3.84 times faster | 3.84 times faster |
| T171 | 8 | 22.83 | 5.417 | 1.401 | 1.341 | 3.87 times faster | 3.87 times faster |
| T256 | 8 |  | 9.111 | 2.482 | 2.286 | 3.67 times faster | 3.67 times faster |
| T342 | 8 |  | 13.50 | 4.230 | 3.825 | 3.19 times faster | 3.19 times faster |
| T512 | 8 |  | 24.16 | 9.920 | 8.342 | 2.44 times faster | 2.44 times faster |
| T32 | 24 | 0.909 | 1.222 | 0.882 | 0.897 | 1.39 times faster | 1.03 times faster |
| T64 | 24 | 1.757 | 2.223 | 0.977 | 0.970 | 2.28 times faster | 1.80 times faster |
| T128 | 24 | 12.80 | 4.929 | 1.963 | 1.893 | 2.51 times faster | 2.51 times faster |
| T171 | 24 | 38.87 | 7.283 | 2.934 | 2.846 | 2.48 times faster | 2.48 times faster |
| T256 | 24 |  | 12.60 | 5.563 | 5.180 | 2.27 times faster | 2.27 times faster |
| T342 | 24 |  | 19.43 | 9.900 | 9.038 | 1.96 times faster | 1.96 times faster |
| T512 | 24 |  | 37.11 | 23.08 | 20.20 | 1.61 times faster | 1.61 times faster |

- **The gate is passed.** At T128 with 8 layers the time step with the DFT in bands is 3.84 times faster
  than today (0.974 instead of 3.745 ms, 1686 instead of 439 simulated years per day). The gate was 1.3.
- **The DFT in bands is ahead of cuFFT in graphs at every resolution and number of layers measured**, in the
  time step 2.0 to 3.9 times from T64 to T512 with 8 layers and 1.6 to 2.5 times with 24. As a stage it is
  10 to 19 times faster at T64 and T128 with the 18 to 73 columns of 8 layers, 7 to 15 times at T256, 3.3 to
  7 times at T512 and 1.5 times at T1024 (level there with 217 columns). With the Legendre stages of today
  a round trip of 73 columns then takes 0.34 instead of 2.15 ms at T128, 1.25 instead of 5.58 ms at T256 and
  6.1 instead of 15.1 ms at T512 (the sums of the two stages), which is what the transform takes on Reactant
  (0.28, 1.22 and 6.4 ms).
- **On the H100 the DFT in bands is also ahead of the Fourier sums from T64 with 73 columns on**: 1.6 to 2.2
  times at T128, 3 to 4 times at T256. The sums are ahead only at T64 with 18 and 33 columns, by less than
  0.01 ms per round trip. The arithmetic of the products gains more from the faster GPU than the sums do.
- **Against the `MatrixSpectralTransform`** the `SpectralTransform` with the DFT in bands is 1.2 (8 layers)
  and 1.8 times (24 layers) faster at T64, and at T32 5 % slower with 8 layers and 3 % faster with 24. At
  T128 and T171, where the benchmark suite still runs the matrix transform, it is 6.5 to 16 times faster.
- **The four-point symmetry** gains 4 % at T128, 9 % at T256, 11 % at T342 and 19 % at T512 on the time step
  with 8 layers (4 to 14 % with 24), and 1.6 to 1.7 times in the stage at T512 and T1024, with half the memory.
- **Paired FFTs** are behind the DFT in bands up to T512 with 73 columns (4.8 against 3.9 ms) and ahead of it
  only with 217 columns at T512 and at T1024, where they are level with the DFT with the four-point symmetry
  (13.4 against 13.3 ms with 73 columns).

What phase 0 decides: the DFT in bands is the default on CUDA at all truncations up to T512 (phase 1), with
Reactant's default number of bands, which is within 6 % of the best with 73 columns up to T512 (with 18 and
33 columns at T512 eight bands are 12 to 20 % faster than the default of four). Above T512
it was not run in a time step and its matrices are 4.5 GB at T1024; FFTs stay the default there until
phase 3. For phase 3 the four-point symmetry comes first: it is at least as fast as the paired FFTs up to
T1024 with 73 columns and improves every resolution from T128 on.

## Summary of changes

Phases with decision gates. Nothing after phase 0 starts before the sign-off of this plan. The Fourier sums
are not part of it, see [`2026-12-14-gpu-fourier-sums.md`](2026-12-14-gpu-fourier-sums.md).

### Phase 0: measurements on an H100 (no code in the repository)

1. `probe_three_way.jl` on an H100 for T64 to T1024 with 1, 18, 33, 73, 217 and 392 columns, with the numbers
   of bands of the A40 sweep. The probe also times the Fourier sums at no extra cost; those lines are kept
   for the other plan.
2. `time_step_sums.jl` on an H100 at T32, T64, T128, T171, T256, T342 and T512 with 8 and 24 layers: cuFFT in
   graphs, the DFT in bands with the east-west and with the four-point symmetry, and the
   `MatrixSpectralTransform` up to T171.
3. The paired FFTs in a time step at T512, with and without Breeze's zero-stuffing of short rings into the
   plans of longer ones.

*Gate:* the time step with the DFT in bands is at least 1.3 times faster than today at T128 with 8 layers on
the H100. If not, stop and report. The results set the defaults of phase 1 and decide phase 3.

### Phase 1: `dft_bands` on the GPU architectures

The DFT in bands of rings as a Fourier stage of the `SpectralTransform` on `GPU()`, built the way #1450 built
`legendre_bands`:

- The code that builds the bands and the matrices moves from `SpeedyTransformsReactantExt.jl` to
  `SpeedyTransforms/src/` (new file `fourier_bands.jl`), as the Legendre bands did. Reactant keeps its
  matrices (with the solid angles and longitude offsets folded in) and its traced array operations.
- On the GPU architectures: a workspace next to the matrices (index tables as `Int32` matrices, two flat
  scratch vectors sized for `S.nlayers` columns, a transform of K columns uses dense parts of them as
  `band_arrays` does), four kernels (pairs of points into the operands, results into the scratch memory of
  the Legendre stage, and the two of the other direction) and one `NNlib.batched_mul!` per band. One copy of
  the matrices, without solid angles and longitude offsets, `batched_transpose` for the inverse.
- The stage computes what the FFTs of a ring compute, into the same scratch memory. The Legendre stage
  (kernels or bands) stays as it is.
- Keyword: `dft_bands` exists and throws on every architecture but Reactant today. Phase 1 allows it on the
  GPU architectures. `default_dft_bands` gets a method per backend as `default_legendre_bands` has: on CUDA
  `default_bands(spectrum)` up to the truncation that phase 0 finds on the H100 and 0 (FFTs) above; on Metal
  and AMDGPU 0 until measured there. With `dft_bands > 0` no FFT plans are made and no graph is captured.
- The struct already has the type parameter `DFTBandsType`, so **no new type parameter**
  (`test/type_name_length.jl` had 20 characters to spare on 2026-12-01; the type of the field gets longer on
  the GPU architectures, to be checked).
- Beyond the probe: an odd number of rings (the ring on the Equator is transformed once, as on Reactant),
  `add` for the inverse, views into a fused parent as the model passes them, grids with an odd number of
  points on a ring (FFTs, as `default_dft_bands` does on Reactant).
- Memory on the device: the matrices (20 MB at T128, 87 MB at T256, 684 MB at T512) and the scratch vectors
  (about 100 MB at T256 and 400 MB at T512 for 73 columns). The packed buffers and plans of the FFTs are not
  needed then.

*Gate:* agrees with the FFT stage on the CPU to rounding in Float64 on all grids (`NNlib.batched_mul!` and
the kernels run on the CPU backend); the GPU tests pass on CUDA; the benchmark suite
(`manual_benchmarking.jl gpu --hi-res`) shows no configuration slower than its stored result by more than its
spread.

### Phase 2: the default transform at low resolution

Decided on 2026-12-14 with the numbers of the implemented code on the H100 (progress file), and on 2026-12-15
for the other GPU backends: `WhichTransform` chooses the `SpectralTransform` at every resolution on every
architecture. The cutoff at T100 below which it was the `MatrixSpectralTransform` on GPUs is gone, also on the
GPU backends whose `SpectralTransform` has FFTs (AMDGPU, Metal): in the stored benchmarks the two transforms
are about equally fast there or the `SpectralTransform` is ahead (AMD GPU without HIP graphs, 8 layers: 2517
against 2474 simulated years per day at T32, 1270 against 1305 at T64, 822 against 794 at T86; Apple M3: 1335
against 912 at T32, 508 against 449 at T43, 66 against 82 at T64, 40 against 21 at T86), so the cutoff bought
nothing but a second code path. The one loss on record is the M3 at T64. With the DFT
the `SpectralTransform` is faster than the matrix transform from T64 on for the `PrimitiveWetModel` with 8 layers
(1.2 times at T64, 2.4 times at T86, 6.9 times at T128), from T43 on with 24 layers and from T32 on for the
`ShallowWaterModel` (1.2 times). At T32 and T43 with 8 layers it is 1 to 2 % slower, which was accepted for
one transform at all resolutions. It also needs far less memory (the matrices of the matrix transform are
375 MB at T64 and 1.2 GB at T86).

### Phase 3: high resolution

As planned on 2026-12-14:

- **The four-point symmetry for the DFT in bands**: the matrices get the folded layout (even and odd orders
  apart), half the memory and 1.2 to 1.5 times faster from T256 on in the probe. The kernels of phase 1 take
  it as one more branch (as `fold` in `dev/fourier_dft.jl`). Reactant can use the same matrices.
- **Paired FFTs** where the matrices do not fit or lose: `forward_loop!` and `inverse_loop!` of
  `gpu_graphs_common.jl` with north + i south, in-place complex plans, one gather and one scatter kernel, and
  Breeze's sharing of plans if it pays. Half the graph nodes, no copies, no new memory. Rings of equal
  length (full grids, the belt of HEALPix) become one FFT.

*Gate:* each at least 10 % on the time step at T512 with 8 layers on the H100, else not worth the code.

What was done on 2026-12-15 (numbers and logs in the progress file):

- **The four-point symmetry is in, in the kernels and on Reactant, and replaces the east-west layout.** A
  ring is symmetric about its axis c and again a quarter of the ring further: the pair at c ± (μ + π) has the
  cosines and sines of the pair at c ± μ times (-1)^m. The four points of such a quad give two sums and two
  differences, one of each for the even and for the odd orders, so that a ring has four matrices
  (orders/2 × n/4) instead of two (orders × n/2). `dft_bands > 0` needs a multiple of four points on every
  ring, which all grids of RingGrids have. `fourier_band_matrices` builds the matrices W (order of a parity,
  quad, ring, part) for all architectures; the kernels are `fold_points_kernel!`, `rotate_orders_kernel!`,
  `unrotate_orders_kernel!` and `unfold_points_kernel!`, on Reactant `bands_fourier_forward` and
  `bands_fourier_inverse` gather four points per quad.
- **The gate is passed**: on the H100 the time step of the `PrimitiveWetModel` at T512 with 8 layers is
  14.7 % shorter (9.94 → 8.48 ms, 41 → 48 simulated years per day), with 24 layers 11.5 %, at T256 6.5 % and
  6.4 %. The Fourier stage alone is 1.2 to 1.3 times faster at T128 and 1.4 to 1.6 times at T512, the
  matrices are half as large (684 → 342 MB at T512). On Reactant the time step at T256 with 8 layers is 2.2 %
  shorter (2.606 → 2.549 ms) and its band matrices take 114 instead of 202 MB.
- **The DFT is the default on the GPU backends up to T1024** (`GPU_DFT_BANDS_MAX_TRUNCATION`, before T512
  and with CUDA only; Metal and AMDGPU use the same number of bands since 2026-12-15 on the user's word,
  without a measurement there). At T1024
  with 8 layers a time step takes 36.5 ms with it and 68.0 ms with FFTs in graphs (5.6 against 3.0 simulated
  years per day), with 12.4 against 11.9 GB in use on the device; its matrices are 2.2 GB there. Above T1024
  it was not measured and FFTs stay the default. The number of bands per truncation (`DEFAULT_BANDS`) stays:
  8 and 16 bands at T512 and 32 at T1024 are within 7 % of the defaults.
- **Its cost: the `ShallowWaterModel` is 8 % slower at T86 and 2 % at T171** on the H100 (0.315 → 0.341 ms
  per step at T86, three rounds of each), within the spread of the rounds from T32 to T64 and at T128 and
  5 % faster at T256; on the A40 nothing is slower. It transforms one to three columns per call, for which
  the stage is bound by launching its kernels and products up to T86 (0.05 ms whatever the layout), so that
  the smaller matrices gain nothing there and single shapes of the batched product are slower. The `PrimitiveWetModel` is equal up to T86 and faster from T128 on. Accepted by the user on
  2026-12-15: the alternative is both layouts with a switch by truncation, and the regime is that of the
  deferred plan for the Fourier sums.
- **Paired FFTs: the gate is not met, they are not implemented.** With the four-point symmetry the DFT in bands
  takes 2.69 ms for the round trip of 73 columns at T512 and 0.88 ms for 18 columns; the paired FFTs of the
  probe of phase 0 took 4.79 ms for 73 columns and 3.1 ms for one. They are behind in every call of a model
  with 8 layers at T512 and cannot gain 10 % there. Where they could be ahead (T1024 with about 100 columns
  or more, GPU backends whose default stays FFTs) was not measured; see "Future work".

### Phase 4: smaller items

As planned on 2026-12-14:

- Full grids on GPUs: one batched FFT for all rings (if not already covered by phase 3).
- Suggestion 3 on the H100: the work group of the Legendre kernels without bands, and the rotation by
  `lon_offsets` and the solid angle applied once per Fourier coefficient in the Fourier stage instead of in
  the inner loop of the Legendre kernel (the scatter kernel of phase 1 already rotates every coefficient
  once). Only if phase 2 makes the kernels without bands the default somewhere.

What was done on 2026-12-15:

- **Full grids: one matrix for all rings** instead of one batched FFT. All rings of a full grid have the same
  DFT matrix; it is kept once and the rings are further columns of the one product (the operands keep their
  layout in memory, only their shape changes, the kernels are the same). With the four-point symmetry the
  Fourier stage of a full Gaussian grid is then 1.7 to 2.5 times faster than with the committed code on the
  H100 at T256 and T512, and the matrices are 0.4 MB instead of 151 MB and 1.6 MB instead of 1.2 GB. Not on
  Reactant, whose products are batched over the rings.
- **One batched FFT for all rings of a full grid is not implemented.** Its two FFTs alone take 0.4 times the
  DFT stage on the H100 (1.18 against 2.95 ms for 73 columns at T512, 0.020 against 0.055 ms for 18 columns
  at T64); with the two kernels it needs to move the coefficients to and from the scratch memory of the
  Legendre transform that is an estimated 1.1 to 1.6 times in the stage and less than 10 % of a time step, for
  a third Fourier stage with its own plans and scratch memory, on full grids only.
- **The Legendre kernels without bands stay as they are** (they are the default below T128 with CUDA since
  phase 2, so the item applied). On the H100 another work group changes the Legendre stage by less than 3 %
  except at T86 with 18 and 33 columns (13 to 15 %, 0.006 to 0.009 ms per round trip). Taking the rotation by
  the longitude offsets and the solid angle out of the kernels gains at most 0.4 % of a time step at T32, 2 %
  at T64 and 5 % at T86, as an upper bound, and needs a second variant of every Legendre kernel for it.

### Phase 5: comparison benchmark of the transforms on CUDA.jl (dropped)

Dropped on 2026-12-15, see the revision log: the comparison of the `MatrixSpectralTransform`, the DFT in
bands and cuFFT in graphs is not a suite of the benchmark suite but a separate verification by the user. The
suite `benchmark202` existed in the working tree from 2026-12-14 to 2026-12-15 and ran once on the H100; its
numbers are in the progress file.

### Phase 6: documentation, changelog

See "Documentation changes". `SpeedyTransforms` is at `1.1.0-DEV`, which covers these additive changes;
`SpeedyWeather` at `0.26.0-DEV` covers a changed default of `WhichTransform`. A line in `CHANGELOG.md` per
pull request. New `gpu-nvidia` benchmarks after phases 1, 2 and 3.

## Testing and verification

- `SpeedyTransforms/test/spectral_transform.jl` (CPU backend of KernelAbstractions, `--check-bounds=yes`), a
  testset for the DFT in bands on the CPU and GPU architectures: both directions against the FFT stage ring by
  ring (FFTW) in Float64 (1e-13) and Float32; 1, 4 and 16 bands; full and octahedral Gaussian,
  Clenshaw-Curtis (odd number of rings), HEALPix and OctaHEALPix grids; one and several columns, fewer than
  `S.nlayers`; `add`; a non-monotonic Legendre shortcut; scratch memory filled with NaN before; the whole
  transform with `dft_bands > 0` against the default, with and without `legendre_bands`; the defaults. The
  existing testset "Fourier transform as truncated DFT only on Reactant" changes with the keyword.
- `SpeedyTransforms/test/reactant/`: the Reactant transform still agrees after its matrix code has moved.
- `SpeedyWeather/test/GPU/spectral_transform.jl` (CUDA and AMDGPU on Buildkite, Metal on GitHub): the same
  against the CPU and against the FFT stage on the device, views into a larger array, the default of the
  backend. `SpeedyWeather/test/GPU/primitive_wet.jl`: a short run with `dft_bands > 0` without NaNs.
- `test/type_name_length.jl`, the JET tests and the Enzyme rules of SpeedyTransforms keep passing (the CPU
  path is not touched; the rule of the GPU Fourier stage needs `add`).
- Accuracy: measured against the FFT stage in Float32, relative to the largest value: 4e-7 (T32) to 1.7e-6
  (T512) for the DFT in bands. Check ten steps of the `PrimitiveWetModel` on the GPU against the CPU, and one
  long run (10 years at T128 with 8 layers) against a run with FFTs.
- Performance: the probes of phase 0, then the benchmark suite against its stored results, the quick
  regression check (`regression.jl check`).

## Documentation changes

- `docs/src/speedytransforms.md`: the Fourier stage on GPUs (FFTs in graphs, the DFT in bands, and what
  phase 3 adds), `dft_bands` and its defaults per backend, with timings.
- `docs/src/architectures_gpu.md`: next to "GPU Graphs", which Fourier stage runs when, and that `nlayers` of
  a `SpectralTransform` is the largest number of columns of a call (suggestion 4).
- Docstrings of `SpectralTransform`, `default_dft_bands`, `WhichTransform` and the new functions.

## To do

As of 2026-12-15, after the commits `0a889f94` and `c8c22673`:

- [ ] **Run the new defaults with Metal and AMDGPU.** The DFT in bands (up to T1024) and, with AMDGPU, the
  Legendre bands (from T128) are the default there since 2026-12-15 with the numbers of bands of CUDA, but
  neither has run on those backends: first the GPU test files (`SpeedyWeather/test/GPU/runtests.jl`, on
  Buildkite for AMDGPU, on the M3 for Metal), then the benchmark suite there to see that the DFT is not slower
  than their FFTs.
- [ ] **A line in `CHANGELOG.md`** for the pull request.
- [x] **The timing of Reactant with one DFT matrix per band** against two copies (job 4032985, H100,
  2026-12-15): the time step of the `PrimitiveWetModel` with 8 layers is 0.4 % (T128), 0.9 % (T256) and 1.0 %
  (T512) slower with one matrix, for half the memory of the DFT matrices; the table is in the progress file.
  One matrix stays.
- [x] **The merge with `origin/mg/reactant-precision`** (#1478, `dft_shift`): merge commit `bf60d3a4` of
  2026-12-15, with the shift rewritten for the quads on Reactant; the shift for the kernels of the other
  architectures, the Jablonowski-Williamson runs with it and the comparison of the Fourier transforms on CUDA
  are in `2026-12-15-dft-shift-kernels-verification.md`.

## Known limitations

As of 2026-12-15 (the list of the draft of 2026-12-14 is replaced: its timings were from the A40 alone).

- Timings are from an Nvidia H100 (the decisions) and an A40 on a shared login node, the transform alone or
  short rollouts as in the benchmark suite. No long run was made with the DFT.
- The DFT in bands is launch-bound for few columns at low resolution: its stage takes 0.05 ms on the H100
  for one to eighteen columns up to T86. The `ShallowWaterModel` is 8 % slower at T86 and 2 % at T171 with the
  four-point symmetry than with the east-west symmetry of `0a889f94` (accepted by the user on 2026-12-15).
- The DFT costs in proportion to the number of columns. A default by truncation alone is tuned to our 18 to
  73 columns per call; Breeze has up to 392. At T1024 only 8 layers were run in a model.
- The matrices of the DFT in bands grow with the cube of the truncation: 342 MB at T512, 2.2 GB at T1024 and
  an estimated 18 GB at T2048 (twice that on Reactant, which keeps a copy for the other direction). Not
  measured above T1024, where FFTs stay the default with CUDA.
- The accuracy of the zonal mean was deferred by the user on 2026-12-15 (a fix is in another branch): the
  products of the DFT accumulate the sum of a ring in Float32. On the A40 with cuBLAS the zonal mean of the DFT
  is 1.4 to 2.2 times less accurate than that of the FFTs (progress file); on Reactant #1478 found 10 to 30
  times and added `dft_shift`, which is not in this branch and is written for the pairs of the east-west
  symmetry: merging it needs the shift for the quads of the four-point symmetry.
- The products of cuBLAS do not replay from a CUDA graph (CUDA.jl 6.4.1), so the Fourier and the Legendre
  stage in bands cannot be recorded into one graph as they are.
- AMDGPU can only be run by the CI, Metal only on the user's M3: the DFT in bands is their default with the
  number of bands of CUDA, and so are the Legendre bands with AMDGPU, but neither is measured or run there.
  `NNlib.batched_mul!` there is rocBLAS and MPSGraph; the Legendre bands were measured with Metal (#1450).
- Reactant keeps one matrix per ring on full grids (its products are batched over the rings); the kernels
  share one.

## Future work

- The Fourier sums at low resolution, which is where the DFT in bands is launch-bound:
  [`2026-12-14-gpu-fourier-sums.md`](2026-12-14-gpu-fourier-sums.md).
- `dft_shift` of #1478 for the four-point symmetry, on Reactant and in the kernels (the fold kernel can
  subtract a per-ring shift at no cost), once the accuracy is taken up again.
- The DFT in bands on AMDGPU and Metal and the Legendre bands on AMDGPU: measure them there (they are the
  default with the numbers of bands of CUDA).
- Paired FFTs, where FFTs stay the default (above T1024 with CUDA, AMDGPU and Metal) and for many columns at
  T1024 (level with the DFT in bands at 73 columns in the probe of phase 0).
- One batched FFT for all rings of a full grid (its FFTs alone take 0.4 times the DFT stage on the H100).
- The banded stages on the CPU.
- One kernel for the scatter of the Fourier stage and the gather of the Legendre stage in bands, which both
  rotate and reorder the same coefficients; with it the rotation by the longitude offsets and the solid angle
  could move out of the Legendre kernels without bands (at most 5 % of a time step at T86).
- One matrix for all rings of a full grid on Reactant.

## Open questions for the sign-off

Settled on 2026-12-14: phase 1 is the DFT in bands, the Fourier sums are deferred to their own plan.

1. **H100 jobs for phase 0.** On 2026-12-14 other GPU jobs of the user were running and pending on `gpushort`
   (two running jobs per user), so none was submitted. Phase 0 needs about one job of an hour.
2. **Defaults.** By truncation per backend as for `legendre_bands`, FFTs above the truncation where the
   matrices get large. A choice per call by the number of columns is not needed up to T256 on the A40: the DFT
   in bands is ahead for every number of columns there.
3. (The comparison benchmark of phase 5: dropped on 2026-12-15.)
4. **Paired FFTs.** They are not a DFT. Do they stay in phase 3 of this plan as the fallback for high
   resolution, or do they move out as the Fourier sums did?
5. **The offer of Breeze.** Its authors offer pull requests for suggestions 1 and 2 on top of #1450.
   Recommendation: answer with the three-way numbers, say that the DFT in bands comes first here, and ask
   them to benchmark their model with `dft_bands` on the branch (with their 392 columns the DFT in bands is
   1.6 times faster than the folded sums at T128 and 3.5 times at T256 in the stage alone, and 0.84 times at
   T64).
6. **Suggestions 5 and 6** (inline per-harmonic derivative functions, public accessors): take them as an API
   for downstream packages, or leave Breeze to read internal fields?
