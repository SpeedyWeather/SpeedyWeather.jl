# Legendre transform in bands of orders on the GPU architectures, with NNlib

> Status: **in progress**. Phases 1 to 3, the documentation and the changelog are done and tested on the CPU, on CUDA, on Reactant and on Metal (an Apple M3, see "Results"), bands the default on CUDA and Metal from T128 on, as part of #1450; the user reviews and commits. Open: AMDGPU (only the CI can run it), the stored `gpu-nvidia` benchmarks (the user merges them).

Date of initial draft: 2026-12-01

Base revision: 4fa22d75dfb85eb7dde0e1bcc64261fce2d77533

## Originating prompt

> What do you think about using the banded Legendre transform with the regular GPU architecture as well? Could that work?

> And there's no way to have it agnostic of the backend and have it work with CUDA, AMD and Metal at the same time or with just minimal extra code?

> make a plan for the banded Legendre on GPU with NNlib

## Revision log

- 2026-12-01: initial draft after the probes below.
- 2026-12-01: sign-off, with a request:

  > Ok we want to tackle this plan, first think about there's also a possibilty to unify the approach with the
  > reactant implementation with just small code reduncancies. We do not want to compromise on performance though

  Outcome in "What can be shared with the Reactant implementation": everything that is built when the
  transform is constructed is shared (bands, matrices, index maps, struct, keyword, defaults), the execution
  stays separate per architecture. Section 1 of "Summary of changes" was extended accordingly (one constructor
  and one struct for all architectures, the index maps of the kernels from the same function as on Reactant).
  The open questions were not answered separately; the implementation follows what the plan proposes in each
  (NNlib as a dependency, on by default only where measured, `legendre_bands > 0` accepted on the CPU).
- 2026-12-01, during the implementation (phases 1 to 3, see "Results"):
  - The matrices of the bands are a vector on the architectures with kernels (a tuple only on Reactant):
    with a tuple the type of the `SpectralTransform` depends on the number of bands and everything is
    compiled again for every number of bands (4 s per transform direction in the tests).
  - The index table of the kernel that writes the rings is sorted by ring, not by order as `jm_indices`:
    2.4 times faster on an H100 (contiguous writes, strided reads). A loop over the layers inside a thread
    instead of one thread per layer was slower for three of the four kernels (1.2 to 1.7 times on the H100,
    up to 4.6 times on an A40) and is not used.
  - One index table serves both the gather of the coefficients and their packing (the same map in both
    directions), and the packing kernel can accumulate (`add`, as the CPU loops do for the Enzyme rules).
  - With bands the polynomials (harmonic, ring) are not kept on any architecture, the CPU included.
  - Default on CUDA: bands from T128 on (`GPU_BANDS_MIN_TRUNCATION`), with the numbers of bands of Reactant
    (`DEFAULT_BANDS`): the best numbers measured on the H100 are the same as on Reactant. Below T128 the
    kernels without bands are faster.

- 2026-12-01, after the implementation, on the open questions:

  > 1) in this PR, 2) yes keep it, 3) I'll do that. Don't commit anything. I am reviewing and commiting myself

  The change is part of #1450 (changelog line added), NNlib stays a dependency of SpeedyTransforms, and the
  user merges the new `gpu-nvidia` benchmarks into `SpeedyWeather/benchmark/README.md`.

- 2026-12-01, Metal on the user's Apple M3:

  > Test the banded legendre transform on Metal

  > this also should be updated in the implementation and the docs that currently disable bands on Metal

  > time Metal bands first

  The GPU tests pass on Metal (see "Accuracy"). Timed on the M3 (see "Metal on an Apple M3" in "Results"):
  the Legendre stage in bands is faster than the kernels from T128 on, so the bands are the default on
  Metal as on CUDA (`default_legendre_bands(::MetalBackend, spectrum)` in `SpeedyTransformsMetalExt`, the
  same rule as for CUDA). The docstrings, `docs/src/architectures_gpu.md`, `docs/src/speedytransforms.md`
  and the test of the defaults in `SpeedyWeather/test/GPU/spectral_transform.jl` follow. AMDGPU stays
  opt-in.

## Problem description

On the GPU architectures (`GPU()` with CUDA, AMDGPU or Metal) the Legendre transform of the
`SpectralTransform` is a pair of KernelAbstractions kernels (`SpeedyTransforms/src/legendre_ka.jl`): one
thread per (ring, order, layer) or per (harmonic, layer), each a serial dot product over the degrees or
the rings. Every thread reads its Legendre polynomials from memory again, so the polynomials are read once
per layer, and the cost grows with the cube of the truncation times the number of layers. At T512 the two
kernels are 15 of the 28 ms of a transform there and back with 73 columns on an H100, at T1024 116 of 150 ms.

On Reactant the same transform is a few batched matrix products in bands of consecutive orders
(`legendre_bands`, see `docs/dev/2026-11/2026-11-30-tf32-transform-precision.md`). A matrix product reuses the
polynomials for all columns. The same products with cuBLAS on the GPU architecture are several times faster
than the kernels, and `NNlib.batched_mul!` reaches the batched product of every backend with one call. This
plan brings the banded Legendre transform to the GPU architectures that way.

## Background

### The Legendre transform on the GPU architectures today

- Spectral → grid: `inverse_legendre_kernel!`, one thread per row of `jm_indices` (ring j, order m) and layer
  k. It sums the polynomials times the coefficients over the degrees, split into even and odd degrees, and
  writes `g_north[m, k, j] = o (even + odd)`, `g_south[m, k, j] = o (even - odd)` with the longitude offset
  `o`, zeros for the orders beyond the Legendre shortcut. A second kernel unscales by the cosine of latitude.
- Grid → spectral: `forward_legendre_kernel!`, one thread per harmonic lm and layer k, a sum over the rings
  of `P[lm, j] ΔΩ_j conj(o) (f_north ± f_south)[m, k, j]`.
- `g_north`, `g_south` are the scratch memory `(nfreq_max, K, nlat_half)` shared with the Fourier transform
  (cuFFT, rocFFT or MPSGraph, with GPU graphs on CUDA).
- The polynomials are held twice on the GPU, `legendre_polynomials` (harmonic, ring) and
  `legendre_polynomials_transposed`, one layout per direction.
- Up to T100 a model uses the `MatrixSpectralTransform` on GPUs by default (`WhichTransform`), so the
  `SpectralTransform` matters from T128 on.
- The GPU path is not differentiated; Enzyme differentiates the CPU loops of `legendre.jl`, which this plan
  doesn't touch.

### The bands of orders (as on Reactant)

An order m only has the degrees l ≥ m, and a ring only has the orders up to its Legendre shortcut. The orders
are grouped into bands of consecutive orders. A band holds one matrix `P` (ring, degree, order, parity) with
only the degrees of its lowest order (per parity of l − m, the north-south symmetry) and the rings from the
first that has its lowest order, zero where a ring or a degree doesn't exist. Both directions use the same
matrix:

```
spectral → grid:  Y[ring, column, order, parity]   = Σ_degree P[ring, degree, order, parity] X[degree, column, order, parity]
grid → spectral:  X[degree, column, order, parity] = Σ_ring   P[ring, degree, order, parity] Y[ring, column, order, parity]
```

with the columns the real and imaginary parts of all layers. With (order, parity) as one batch dimension these
are batched matrix products, `Y = P ⊠ X` and `X = Pᵀ ⊠ Y`. The code that builds the bands
(`order_bands`, `legendre_band_matrices`, `band_indices`) is in `SpeedyTransformsReactantExt.jl`.

### What can be shared with the Reactant implementation

Both implementations do the same three steps per direction with the same matrices: the coefficients (or the
rings) into the operands of the bands, one batched product per band, the results into the rings (or the
coefficients). They differ in how these steps have to be executed:

| | Reactant | GPU architectures |
| --- | --- | --- |
| Execution | traced array operations on values; XLA fuses them, chooses the layouts and allocates nothing | kernels in place on preallocated memory; every array operation is a launch of its own, nothing is fused |
| Neighbour, the Fourier stage | truncated DFT on real arrays (order, ring, real/imaginary, north/south, column); longitude offsets and solid angles are in the DFT matrices | FFTs on the complex scratch memory (frequency, column, ring); longitude offsets and solid angles are applied in the Legendre stage, zeros beyond the truncation are written by it |
| Product | `Ops.dot_general`, any layout of the operands, precision per product | `NNlib.batched_mul!` on plain 3D arrays, batch dimension last |

**Shared at no cost: everything that is built with the transform.**

- The bands (`order_bands`) and their number per truncation (`DEFAULT_BANDS`).
- The matrices. The layout on Reactant, (ring, degree, order, parity) with the batch dimensions last, is the
  one a strided batched product of BLAS needs too, with (order, parity) as its one batch dimension. One
  function fills them on the host for every architecture.
- The index maps between the packed coefficients and the operands of a band (`band_indices`): constants of
  the traced program on Reactant, index tables of the kernels on the GPU architectures.
- The struct in `S.legendre_bands`, the keyword `legendre_bands` and its meaning, `show`, the tests of the
  structure of the bands, the documentation.

That is the part where the mistakes are made (padding, parity, Legendre shortcut, which ring has which order).

**Not shared: the execution.** The two ways to share it both cost performance on one side:

- *The array operations of Reactant on the GPU architectures* (with `NNlib.batched_mul` as the product).
  `bands_legendre_inverse` is about 20 array operations with one band and about 10 more per further band,
  each a launch and an allocation on a GPU architecture, plus the conversion to the complex scratch memory.
  Estimated from the logs of the emulation (not measured): a launch-bound broadcast costs 7 µs on the H100
  (8 of them in 0.055 ms at T128), so one band costs at least 0.14 ms per direction at T128, where today's
  kernel takes 0.10 ms; at T512 about 8 passes over the results instead of one take about 3 ms per direction
  against the 1.3 ms of the emulation with one pass, and allocate several times the 271 MB of the operands
  in every transform.
- *The kernels of the GPU architectures on Reactant.* It could be traced: Reactant raises KernelAbstractions
  kernels (the rest of the model runs that way) and `ReactantNNlibExt` has `batched_mul!` (a `dot_general`
  with the precision of `Reactant.with_config`, plus a `permutedims` of the result). But the kernels write
  the complex scratch memory with the longitude offsets applied, which the truncated DFT of Reactant does not
  read: its Fourier stage would have to be changed and timed again in the time step at every resolution (a
  step at T128L8 is limited by its number of kernels, 76 at about 9 µs), and the index tables would be data
  of the program instead of constants. That would save the 53 lines of `bands_legendre_inverse` and
  `bands_legendre_forward`. Not tested and not pursued.

**What remains twice** are these three steps: 53 lines of traced array operations on Reactant (unchanged) and
four kernels with two functions that launch them on the GPU architectures, both on the same matrices and index
maps, tested against the same transform on the CPU.

### Batched matrix products on every backend

`NNlib.batched_mul!(C, A, B)` multiplies 3D arrays along their third dimension and dispatches through NNlib's
own extensions (read in NNlib 0.9.42 to 0.9.61):

| Backend | Call | Checked how |
| ------- | ---- | ----------- |
| CUDA | `CUBLAS.gemm_strided_batched!` | measured: 0.632 ms against 0.634 ms for the direct call, same result (A40, a band at T512) |
| AMDGPU | `rocBLAS.gemm_batched!` | read in `NNlibAMDGPUExt`, not run |
| Metal | `MPS.matmul!` on 3D arrays (Float16, Float32, operands plain `MtlArray`s) | read in `NNlibMetalExt`; later run on an Apple M3, the operands of the bands are plain `MtlArray`s |
| any other array, CPU | a loop of `mul!` over the batch (`batched_mul_generic!`) | measured on CUDA: 3.5 ms for the same product |

`batched_transpose(P)` becomes the transpose flag of the BLAS call, no copy. NNlib depends on Adapt, Atomix,
BFloat16s, ChainRulesCore, GPUArraysCore, KernelAbstractions, PrecompileTools, ScopedValues and standard
libraries, and supports Julia 1.10.

cuBLAS computes these products in Float32 with the default math mode of CUDA.jl (relative error 1.3e-6
against Float64 for operands with a large mean, the same as on the CPU; 7.9e-5 with `FAST_MATH`, which is
TF32). The reduced precision that XLA uses by default on Reactant is not the default here.

### Measurements

H100, CUDA.jl 6.4.1, Float32, 73 columns (what a `PrimitiveWetModel` with 8 layers transforms at once), 4
bands, times in ms as spectral → grid / grid → spectral. "Banded" is the batched products with cuBLAS on
random matrices of the shapes of the bands plus an emulation of the operations around them with array
operations of the same memory traffic (gather into the layout of the bands, sums and differences of the
hemispheres, gather of the packed coefficients). Scripts and logs:
`/p/tmp/maxgelbr/code/claude_tf32_precision_2026-11-30/dev/` (`probe_gpu_legendre_gemm.jl`,
`probe_gpu_legendre_glue.jl`, `check_cublas_precision.jl`, `probe_nnlib_batched_mul.jl`, `logs/gpulegendre-*`,
`logs/gpuglue-*`).

| | T128 | T256 | T512 | T1024 |
| --- | --- | --- | --- | --- |
| Transform today, there and back | 2.24 | 6.95 | 27.9 | 149.9 |
| of that: Legendre kernels | 0.10 / 0.13 | 0.73 / 1.10 | 6.06 / 9.01 | 45.5 / 70.9 |
| of that: the rest (Fourier) | 1.19 / 0.82 | 2.95 / 2.17 | 7.21 / 5.66 | 18.4 / 15.1 |
| Banded: products only | 0.06 / 0.06 | 0.15 / 0.16 | 0.64 / 0.76 | 3.96 / 4.60 |
| Banded: products and the operations around them | 0.30 / 0.29 | 0.47 / 0.49 | 1.34 / 1.45 | 6.09 / 6.69 |
| Legendre stage, kernels against banded | 0.4× | 1.9× | 5.4× | 9.1× |
| Transform there and back with banded Legendre (estimate) | 2.60 | 6.08 | 15.7 | 46.3 |

- The gain grows with the resolution: nothing at T128 (the banded stage is slower there), 13 % of the
  transform at T256, 44 % at T512, 69 % at T1024.
- At T128 and T256 the operations around the products cost 0.18 ms per gather whatever the size: four
  separate launches of a broadcast in the emulation. Kernels that cover all bands in one launch (see
  "Summary of changes") should lower this; where the crossover is has to be measured with the implementation.
- Estimate for a time step of the `PrimitiveWetModel` with 8 layers (one transform of 51 columns to the grid
  and one of 73 columns back per step, times scaled with the columns, time steps from the SYPD of
  `SpeedyWeather/benchmark/README.md`, `gpu-nvidia`): T256 10.5 → 9.7 ms (8 % less), T512 37.3 → 26.4 ms
  (29 % less). These are estimates from the transform alone, not measurements of a time step.
- Memory at T512 / T1024: polynomials of 4 bands 213 MB / 1.69 GB instead of the two copies of today, 405 MB /
  3.23 GB. The operands and results of the products are new scratch memory, 271 MB / 1.08 GB for 73 columns
  (proportional to the number of columns).
- With a banded Legendre stage the Fourier stage is most of the transform (72 % at T1024), see "Future work".

## Summary of changes

### 1. Shared band code (refactor, no change of behaviour)

Move what builds the bands from `SpeedyTransformsReactantExt.jl` to a new `SpeedyTransforms/src/legendre_bands.jl`
(see "What can be shared with the Reactant implementation"): `dense_position`, `dense_lhalf`,
`first_harmonic_of_order`, `order_bands`, `band_indices` and `legendre_band_matrices`, which becomes one
method for all architectures (matrices filled on the host, then moved with `on_architecture`). It returns a
struct `LegendreBands` with the fields `bands` and `polynomials` that the Reactant extension reads today, and
a field for what only the kernels need (see section 2), `nothing` on Reactant. The Reactant extension keeps
only its two traced functions `bands_legendre_inverse` and `bands_legendre_forward`, unchanged.

### 2. Banded Legendre transform for KernelAbstractions architectures

In `legendre_bands.jl`, for any architecture but Reactant (which keeps its own path, as it has to pass the
precision of the products to XLA):

- The struct `LegendreBands` of section 1 as the value of the existing field `S.legendre_bands` (type
  parameter `LegendreBandsType`, `nothing` without bands): the bands and per band the matrix `P` (flattened as
  on Reactant, reshaped to (ring, degree, order × parity) for the product), and for the kernels the index
  tables (built from `band_indices`, the maps Reactant uses) and two flat scratch buffers for the
  operands `X` (degree, column, order × parity) and `Y` (ring, column, order × parity) of all bands, sized for
  `S.nlayers` columns. A transform of K columns uses a contiguous prefix of a band's part of the buffer,
  reshaped to (rows, 2K, batch), so that the products always see plain device arrays (the Metal path needs
  them; whether a reshaped contiguous view is a plain array on AMDGPU and Metal is to be checked, otherwise
  buffers per K as the FFT plans have).
- Spectral → grid, three steps:
  1. `gather_band_coefficients_kernel!`: one launch for all bands, the packed coefficients (lm, k) into `X`,
     real and imaginary parts as columns, zeros for the padding.
  2. `NNlib.batched_mul!(Y_band, P_band, X_band)` per band.
  3. `combine_rings_kernel!`: one launch over the rows of `jm_indices` and the layers, as today's kernel:
     `g_north[m, k, j] = o (even + odd)`, `g_south[m, k, j] = o (even − odd)` from `Y`, zeros beyond the
     Legendre shortcut and for rings a band doesn't have, the unscaling by the cosine of latitude included.
- Grid → spectral, three steps:
  1. `symmetrize_rings_kernel!`: one launch, `ΔΩ_j conj(o) (f_north ± f_south)[m, k, j]` into `Y`.
  2. `NNlib.batched_mul!(X_band, batched_transpose(P_band), Y_band)` per band.
  3. `pack_coefficients_kernel!`: one launch over the harmonics and layers, `X` into the packed coefficients.
- `_legendre!` of `legendre_ka.jl` (and, for the opt-in on the CPU, of `legendre.jl`) calls these if
  `S.legendre_bands` is not `nothing`. The field's type is a type parameter, so the branch is resolved when
  compiling.
- With bands the two copies of the polynomials are not built on the GPU (`legendre_polynomials` with zero
  latitudes as on Reactant, `legendre_polynomials_transposed` empty).
- Nothing changes in the CUDA, AMDGPU and Metal extensions, and nothing in the Fourier transform, its scratch
  memory or its GPU graphs.

### 3. Keyword and defaults

- `legendre_bands::Integer` exists as a keyword of `SpectralTransform`. Today it throws an `ArgumentError`
  for values above 0 on other architectures than Reactant; it will be accepted on every architecture.
- `default_legendre_bands(::GPU, spectrum)`: 0 (the kernels of today) up to a truncation that the
  measurements of phase 3 set (128 by the probes), the numbers of `DEFAULT_BANDS` above. Backend-dependent as
  `default_gpu_graphs` is: on by default where it was measured (CUDA), opt-in on AMDGPU and Metal until
  someone has measured it there.
- 0 on the CPU by default. Above 0 it runs the same kernels on the CPU backend of KernelAbstractions and the
  products as BLAS calls per order: for the tests in the CI without a GPU, not evaluated for speed.

### 4. Dependency and versions

- `NNlib` in `[deps]` of `SpeedyTransforms/Project.toml`, compat `0.9.42` (the oldest version read that has
  the batched products of all three backends).
- SpeedyTransforms is at `1.1.0-DEV` on the base revision, which covers this additive change.
  `SpeedyWeather/Project.toml` only needs its compat entry raised if a default of a model depends on it.
- `CHANGELOG.md` line with the number of the pull request.

### Phases and decision gates

1. Refactor of section 1. Gate: the Reactant tests of the transform pass unchanged.
   **Done.** `SpeedyWeather/test/reactant/test_transform.jl` passes on the Reactant CPU backend with the
   final code (1937 tests; one test changed, see "Testing and verification").
2. Implementation of section 2 and the keyword, tests on the CPU (see "Testing"). Gate: agrees with the loops
   of the CPU transform to rounding in Float64. **Done.** The whole test suite of SpeedyTransforms passes
   with `--check-bounds=yes` on Julia 1.12.2 (the JET and Enzyme tests included), the band tests also on
   Julia 1.10.10.
3. CUDA: accuracy against the CPU on the A40 and an H100; timings of the transform alone at T128, T256, T512
   and T1024 for 1, 8, 51, 73 and 217 columns and 1, 4, 8 and 16 bands against the kernels; then the time
   step with `manual_benchmarking.jl gpu --hi-res` against the stored `gpu-nvidia` results. Gate: bands
   become the default on CUDA from the lowest resolution where the time step is faster; no configuration of
   the stored benchmarks may become slower by more than their spread. If the gain of the time step at T512
   is below 10 %, stop and report before going on. **Done, gate met** (see "Results"). The GPU tests of the
   transform and of the `PrimitiveWetModel` pass on an A40 (201 tests); the accuracy was checked on the A40
   only, the H100 runs were timings and model runs.
4. AMDGPU and Metal through the GPU tests in the CI (Buildkite for AMDGPU, `CI_Metal_GPU.yml`), opt-in there.
   **Metal done** locally on an Apple M3: tests (see "Accuracy") and timings (see "Metal on an Apple M3"),
   bands the default from T128 on as on CUDA. **AMDGPU open**: the tests are written, they have not run
   there.
5. Documentation, changelog, new `gpu-nvidia` benchmarks. **Documentation** (not built locally) **and
   changelog done.** For the stored benchmarks a full `manual_benchmarking.jl gpu --hi-res` run on the final
   code was submitted (Slurm 3704029, results in `tree_v5/SpeedyWeather/benchmark/` of the work directory);
   the user merges them into the repository.

## Results

Implemented as planned in sections 1 to 4 (uncommitted in the main checkout), with the changes of the
revision log. Scripts, logs and frozen copies of the code for the cluster:
`/p/tmp/maxgelbr/code/claude_banded_legendre_2026-12-01/` (`dev/time_gpu.jl`, `dev/probe_kernel_variants.jl`,
`dev/check_gpu.jl`, `dev/run_gpu_tests.jl`, `dev/run_test_transform.jl`, `logs/`).

### The transform alone on an H100

Spectral → grid → spectral, Float32, octahedral Gaussian grid, CUDA.jl 6.4.1, NNlib 0.9.61, the kernels
without bands against bands (`logs/legendre-bands3-t*.log`). Times in ms, in brackets the two Legendre stages:

| | Columns | Kernels | 1 band | 4 bands | 8 bands | 16 bands |
| --- | --- | --- | --- | --- | --- | --- |
| T32 | 73 | 0.356 (0.015 / 0.014) | 0.378 (0.027 / 0.026) | | | |
| T64 | 73 | 0.822 (0.026 / 0.029) | 0.834 (0.035 / 0.031) | | | |
| T96 | 73 | 1.448 (0.052 / 0.064) | 1.449 (0.053 / 0.041) | | | |
| T128 | 1 | 1.601 (0.028 / 0.027) | 1.591 (0.022 / 0.025) | 1.664 | 1.744 | 1.889 |
| T128 | 73 | 2.228 (0.095 / 0.129) | 2.137 (0.075 / 0.078) | 2.167 | 2.239 | 2.422 |
| T128 | 217 | 3.021 (0.248 / 0.358) | 2.753 (0.189 / 0.162) | 2.731 | 2.788 | 2.951 |
| T256 | 1 | 3.756 (0.050 / 0.049) | 3.967 | 3.926 (0.063 / 0.065) | 3.902 | 4.072 |
| T256 | 8 | 4.268 (0.078 / 0.110) | 4.150 | 4.172 (0.085 / 0.079) | 4.259 | 4.418 |
| T256 | 51 | 6.236 (0.537 / 0.783) | 5.213 | 5.172 (0.195 / 0.173) | 5.223 | 5.402 |
| T256 | 73 | 6.953 (0.740 / 1.097) | 5.661 | 5.556 (0.264 / 0.251) | 5.593 | 5.713 |
| T256 | 217 | 11.80 (2.205 / 3.249) | 7.723 | 7.477 (0.642 / 0.560) | 7.457 | 7.551 |
| T512 | 1 | 9.401 (0.217 / 0.175) | 9.446 | 9.312 (0.181 / 0.190) | 9.297 | 9.449 |
| T512 | 8 | 11.80 (0.676 / 1.002) | 10.74 | 10.61 (0.226 / 0.254) | 10.63 | 10.78 |
| T512 | 51 | 22.88 (4.313 / 6.480) | 14.12 | 13.58 (0.743 / 0.758) | 13.52 | 13.61 |
| T512 | 73 | 27.93 (6.058 / 8.993) | 15.98 | 15.13 (1.111 / 1.140) | 14.99 | 15.05 |
| T512 | 217 | 62.04 (17.66 / 26.44) | 25.66 | 23.54 (2.849 / 2.777) | 23.16 | 23.11 |
| T1024 | 1 | 23.51 (0.783 / 1.020) | 25.21 | 23.80 | 23.67 | 23.53 (0.697 / 1.116) |
| T1024 | 8 | 36.50 (4.950 / 7.724) | 27.41 | 26.27 | 26.25 | 26.74 (1.506 / 1.417) |
| T1024 | 51 | 113.4 (32.33 / 50.68) | 42.22 | 38.45 | 37.79 | 37.36 (3.515 / 3.475) |
| T1024 | 73 | 149.8 (45.60 / 70.69) | 52.46 | 45.61 | 44.50 | 44.05 (5.303 / 5.263) |
| T1024 | 217 | 395.9 (132.9 / 208.5) | 101.5 | 85.18 | 82.29 | 80.66 (13.27 / 12.89) |

- With 73 columns and the default number of bands the transform there and back takes 4 % less at T128, 20 %
  at T256, 46 % at T512 and 71 % at T1024, as estimated from the emulation or better (estimates: 2.60, 6.08,
  15.7 and 46.3 ms; measured: 2.14, 5.56, 15.1 and 44.0 ms). The Legendre stages alone are 1.5 (T128),
  3.6 (T256), 6.7 (T512) and 11 times (T1024) faster.
- The best number of bands is 1 at T128, 4 at T256, 4 to 16 at T512 and 16 at T1024: the table of Reactant
  (`DEFAULT_BANDS`, 1 up to T128, 4 up to T512, 16 above) fits here too and is used for both.
- Below T128 one band is slower than the kernels (6 % of the transform at T32, 1.5 % at T64, equal at T96):
  its three kernel launches and one product cost more than one launch. Hence no bands by default below T128.
- For a single column the bands are within the noise of the kernels with the default number of bands; with
  one band at T1024 the product of a padded matrix for one column costs twice the kernels.
- The steps of the banded Legendre stages at T512 with 4 bands and 73 columns: gather 0.105 + products 0.642
  + rings 0.383 ms, and sums 0.263 + products 0.765 + coefficients 0.128 ms. The kernels around the products
  are 43 % of the stage.
- Memory at T512 / T1024 (4 / 16 bands, 73 columns): matrices 213 MB / 1.37 GB instead of polynomials of
  405 MB / 3.23 GB, scratch memory of the products 271 MB / 964 MB, index tables 9 / 32 MB.
- With the banded Legendre stage the Fourier stage is 85 % of the transform at T512 (12.9 of 15.1 ms).

### The time step of the `PrimitiveWetModel`

The resolution sweep of the benchmark suite (`manual_benchmarking.jl gpu --hi-res --suites benchmark201`) on
H100s, once with the kernels (frozen copy with `default_legendre_bands` 0, `logs/bench-kernels-*.log`) and
once with the bands as the default from T128 on (`logs/bench-bands-*.log`), each the median of 5 timed runs.
Time per step in ms and simulated years per day:

| | Layers | Kernels [ms] | Bands [ms] | Change | Kernels [SYPD] | Bands [SYPD] |
| --- | --- | --- | --- | --- | --- | --- |
| T32 | 8 | 0.87 | 0.87 | +0 % | 7522 | 7522 |
| T43 | 8 | 0.81 | 0.82 | +1 % | 6058 | 5993 |
| T64 | 8 | 1.01 | 1.03 | +2 % | 3258 | 3192 |
| T86 | 8 | 1.96 | 1.97 | +1 % | 1257 | 1251 |
| T128 | 8 | 3.94 | 3.79 | -4 % | 417 | 434 |
| T171 | 8 | 5.77 | 5.48 | -5 % | 214 | 225 |
| T256 | 8 | 10.54 | 9.21 | -13 % | 77.9 | 89.2 |
| T342 | 8 | 16.98 | 13.63 | -20 % | 36.3 | 45.2 |
| T512 | 8 | 35.96 | 24.42 | -32 % | 11.4 | 16.8 |
| T86 | 16 | 3.13 | 3.15 | +1 % | 786 | 781 |
| T128 | 16 | 4.62 | 4.40 | -5 % | 356 | 373 |
| T171 | 16 | 7.02 | 6.44 | -8 % | 176 | 191 |
| T256 | 16 | 13.73 | 11.00 | -20 % | 59.8 | 74.7 |
| T342 | 16 | 23.65 | 16.71 | -29 % | 26.0 | 36.9 |
| T512 | 16 | 54.23 | 31.35 | -42 % | 7.57 | 13.1 |
| T86 | 24 | 3.60 | 3.62 | +1 % | 685 | 682 |
| T128 | 24 | 5.31 | 5.00 | -6 % | 309 | 329 |
| T171 | 24 | 8.21 | 7.37 | -10 % | 150 | 167 |
| T256 | 24 | 16.75 | 12.73 | -24 % | 49.0 | 64.5 |
| T342 | 24 | 29.81 | 19.62 | -34 % | 20.7 | 31.4 |
| T512 | 24 | 72.50 | 37.69 | -48 % | 5.66 | 10.9 |

- The time step is 4 to 6 % shorter at T128, 13 to 24 % at T256, 20 to 34 % at T342 and 32 to 48 % at T512,
  more with more layers. The estimates from the transform alone were 8 % at T256 and 29 % at T512 with 8
  layers.
- The run with the kernels reproduces the stored `gpu-nvidia` results (417, 78, 36 and 11 SYPD at T128, T256,
  T342 and T512 with 8 layers against 427, 78, 36 and 11).
- Below T128 and with the `MatrixSpectralTransform` (12 more configurations of the suite) both runs execute
  the same code. They differ by -7 to +2 %, which is the noise between two runs on different nodes; no
  configuration became slower by more than that.
- Gate of phase 3: met. The gain at T512 is well above 10 %, and the bands are faster in the time step from
  T128 on, where they became the default.
- The stored `gpu-nvidia` results in `SpeedyWeather/benchmark/README.md` are not updated: a run of only this
  suite would replace all stored results of the architecture, and a benchmark job of the user was writing to
  that file. See phase 5 for the full run.

### Variants of the kernels around the products

`dev/probe_kernel_variants.jl`, 73 columns, 4 bands, ms on the H100 at T512 (A40 in brackets):

| Kernel | As implemented first (one thread per row and layer) | Rows sorted by ring | Loop over the layers in a thread |
| --- | --- | --- | --- |
| Rings from the results (`combine_rings_kernel!`) | 0.908 (1.794) | 0.384 (1.673) | 1.501 (8.280) |
| Sums of the rings (`symmetrize_rings_kernel!`) | 0.265 (1.217) | 0.913 (2.049), both in groups of 256 threads | 0.326 (3.794) |
| Gather of the coefficients | 0.107 (0.494) | | 0.129 (0.646) |
| Packing of the coefficients | 0.130 (0.702) | | 0.123 (0.757) |

A kernel is fastest when its writes are contiguous and its reads strided, not the other way round. The
table of `combine_rings_kernel!` is therefore sorted by ring (writes along the frequencies of a ring), the
others already write contiguously. Groups of 256 threads along the rows instead of the 16 × 16 of
`launch!` gain up to 35 % on the gather and the packing on the H100 (0.03 to 0.05 ms at T512) and are
not used.

### Accuracy

- CPU (`SpeedyTransforms/test/spectral_transform.jl`): the banded transform agrees with the loops within
  100 eps in Float32 and Float64 for 1, 3 and more bands than orders, on the full and octahedral Gaussian
  and the HEALPix grid, with a non-monotonic Legendre shortcut, for fewer layers than the transform has,
  and with the scratch memory of the products filled with NaN before.
- CUDA on an A40 (`dev/check_gpu.jl`, T32, three grids, Float32 and Float64, 1 and 4 bands and one band per
  order): largest
  difference to the CPU transform and to the kernels on the device 2.7 eps of the largest value.
- Metal on an Apple M3 (10 GPU cores, macOS 15.7, Julia 1.12.7, Metal.jl 1.11.1, NNlib 0.9.60, without
  `--check-bounds=yes`): `SpeedyWeather/test/GPU/spectral_transform.jl` passes (174 tests, of which 103
  in the testset of the bands), as do the `PrimitiveWetModel` tests of `primitive_wet.jl` (the run with
  `legendre_bands = 2` included). The matrices, operands and results of a band (`band_arrays`, also for
  fewer layers than the transform has) are plain `MtlArray`s, so NNlib calls `MPS.matmul!` and not its
  fallback with one product per order. NaN in the result buffer before a product (β = 0) doesn't survive
  it, in a band at offset 0 or behind it.

### NNlib as a dependency

- `using SpeedyTransforms` takes 0.07 s longer on the CPU (NNlib 0.05 s, ChainRulesCore and extensions the
  rest) of 2.8 s.
- NNlib brings extensions of its own that are loaded with packages SpeedyWeather is used with:
  `NNlibFFTWExt`, `NNlibEnzymeCoreExt`, `NNlibCUDAExt` (precompiles in 13 s), `NNlibReactantExt` and
  Reactant's `ReactantNNlibExt`. The Reactant tests of the transform pass with them.
- Environments with a `Manifest.toml` from before need `Pkg.resolve()`. `SpeedyWeather/test` currently does
  not resolve for another reason (Terrarium 0.1.7 pinned in the manifest, 0.2 required).

## Testing and verification

- `SpeedyTransforms/test/spectral_transform.jl` (CPU, with `--check-bounds=yes`), testset "Legendre transform
  in bands of orders": the transform with `legendre_bands = 1, 3` and more bands than orders against the
  default on the CPU, both directions, with and without `unscale_coslat`, Float32 and Float64 (within 100
  eps), full, octahedral and HEALPix grids (an odd number of rings, a ring on the Equator), vectors, several
  layers, fewer layers than `S.nlayers`, a non-monotonic Legendre shortcut, accumulation (`add`), the scratch
  memory of the products filled with NaN before; the structure of the bands and of the index tables; the
  defaults. The structure tests of the Reactant tests were copied, not moved, so that file tests what it did.
- `SpeedyTransforms/test/type_name_length.jl` keeps passing (the type parameter stays `Nothing` on the CPU by
  default, margin unchanged at 20 characters).
- `SpeedyWeather/test/GPU/spectral_transform.jl` (CUDA and AMDGPU on Buildkite, Metal on GitHub), testset
  "Legendre transform in bands of orders": the banded transform against the CPU and against the kernels on
  the device with NaN in all scratch memory before, a non-monotonic Legendre shortcut, the default number of
  bands of the backend, views into a larger array as the model's variables are. The tests of the kernels
  without bands now ask for `legendre_bands = 0`. `SpeedyWeather/test/GPU/primitive_wet.jl`: a short
  `PrimitiveWetModel` run with `legendre_bands = 2` without NaNs.
- `SpeedyWeather/test/reactant/test_transform.jl`: the test that `legendre_bands > 0` throws on the CPU is
  replaced by one that the CPU and Reactant build the same bands and matrices; otherwise unchanged.
- Performance as in phase 3, with the benchmark suite and its stored results as the reference.

## Documentation changes

- `docs/src/speedytransforms.md`: "Bands of orders in the Legendre transform" moves out of the Reactant
  section into one for all architectures: what a band is, the keyword and its defaults per architecture, the
  memory of the polynomials and of the scratch buffers, timings.
- `docs/src/architectures_gpu.md`: a paragraph next to "GPU Graphs" on the Legendre transform in bands on
  GPUs, its default per backend and how to switch it.
- Docstrings of `SpectralTransform`, `default_legendre_bands` and the new functions.

## Known limitations

- The operations around the products are four kernel launches per transform there and back plus one product
  per band and direction, against two or three launches today. At low resolution that is slower, hence the
  kernels stay and the default depends on the truncation.
- New scratch memory proportional to the number of columns: at T512 with 24 layers (217 columns) about 0.8
  GB, next to 1 GB of scratch memory for the Fourier transform today.
- AMDGPU was only read in the source of NNlib. `rocBLAS.gemm_batched!` may be slower relative to the kernels
  than cuBLAS is.
- On Metal the Fourier stage (without GPU graphs there) is 90 % or more of the transform, so the faster
  Legendre stage in bands changes the transform as a whole by less than the noise of its timings on an M3.
  The time step of a model on Metal was not timed.
- The timings of the banded stage in "Background" contain an emulation, not the kernels of this plan; those
  of the implementation are in "Results".
- The scratch memory of the products is part of the `SpectralTransform` (as the work buffers of the GPU
  graphs are), not of the `ScratchMemory` that a transform can be given: transforms with the same
  `SpectralTransform` must not run concurrently.
- Every transform creates a few array wrappers per band (views into the scratch memory, reshaped), no
  copies of data.
- No Float64 on Metal (as everywhere on Metal).

## Future work

- The Fourier stage: after this change it is most of the transform on the GPU architectures (measured: 85 %
  at T512, 76 % at T1024 with 73 columns), and at T128 to T512 it alone takes longer than the whole transform
  on Reactant (0.28, 1.22 and 6.4 ms there and back). The truncated DFT in bands of rings with `NNlib.batched_mul!` is the candidate; it needs its own
  plan (memory of the matrices, CUDA graphs, where FFTs win again).
- The banded Legendre transform on the CPU with BLAS, if it turns out faster than the loops (it would need
  rules or a check for Enzyme).
- Recording the products into the CUDA graphs of the Fourier stage.
- The crossover to the `MatrixSpectralTransform` (T100 on GPUs today) may move.

## Open questions for the sign-off

Not answered at the sign-off; what the implementation does is noted with each.

1. NNlib as a hard dependency of SpeedyTransforms (as asked for), not three one-line methods in the existing
   extensions? Implemented as a hard dependency, see "NNlib as a dependency" for what it costs. Confirmed
   afterwards: it stays.
2. Default on for CUDA above the measured truncation, opt-in on AMDGPU and Metal until measured there?
   Implemented so: CUDA from T128 on. Later Metal too, from T128 on, after tests and timings on an M3.
3. Accept `legendre_bands > 0` on the CPU for the tests, without making it a default? Implemented so.
4. Its own pull request on top of `mg/reactant-precision` once that is merged? Decided afterwards: part of
   #1450. The changes are in the working tree of `mg/reactant-precision`, the user reviews and commits them.
5. The Fourier stage as a separate plan afterwards, or in this one? Not part of this implementation.
