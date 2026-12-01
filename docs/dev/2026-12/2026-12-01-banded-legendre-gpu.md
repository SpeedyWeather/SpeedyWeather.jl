# Legendre transform in bands of orders on the GPU architectures, with NNlib

> Status: **planned**. Probes on an H100 are done (see "Background"); nothing is implemented, the plan awaits sign-off and the answers to the open questions at the end.

Date of initial draft: 2026-12-01

Base revision: 4fa22d75dfb85eb7dde0e1bcc64261fce2d77533

## Originating prompt

> What do you think about using the banded Legendre transform with the regular GPU architecture as well? Could that work?

> And there's no way to have it agnostic of the backend and have it work with CUDA, AMD and Metal at the same time or with just minimal extra code?

> make a plan for the banded Legendre on GPU with NNlib

## Revision log

- 2026-12-01: initial draft after the probes below.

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

### Batched matrix products on every backend

`NNlib.batched_mul!(C, A, B)` multiplies 3D arrays along their third dimension and dispatches through NNlib's
own extensions (read in NNlib 0.9.42 to 0.9.61):

| Backend | Call | Checked how |
| ------- | ---- | ----------- |
| CUDA | `CUBLAS.gemm_strided_batched!` | measured: 0.632 ms against 0.634 ms for the direct call, same result (A40, a band at T512) |
| AMDGPU | `rocBLAS.gemm_batched!` | read in `NNlibAMDGPUExt`, not run |
| Metal | `MPS.matmul!` on 3D arrays (Float16, Float32, operands plain `MtlArray`s) | read in `NNlibMetalExt`, not run |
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

Move what builds the bands from `SpeedyTransformsReactantExt.jl` to a new `SpeedyTransforms/src/legendre_bands.jl`,
on host arrays: `dense_position`, `dense_lhalf`, `first_harmonic_of_order`, `order_bands`, `band_indices` and
the part of `legendre_band_matrices` that fills the matrices. The Reactant extension keeps its traced
transforms and only moves the matrices to the device.

### 2. Banded Legendre transform for KernelAbstractions architectures

In `legendre_bands.jl`, for any architecture but Reactant (which keeps its own path, as it has to pass the
precision of the products to XLA):

- A struct `LegendreBands` as the value of the existing field `S.legendre_bands` (type parameter
  `LegendreBandsType`, `nothing` without bands): the bands, per band the matrix `P` as a 3D device array
  (ring, degree, order × parity), the index tables of the kernels, and two flat scratch buffers for the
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
2. Implementation of section 2 and the keyword, tests on the CPU (see "Testing"). Gate: agrees with the loops
   of the CPU transform to rounding in Float64.
3. CUDA: accuracy against the CPU on the A40 and an H100; timings of the transform alone at T128, T256, T512
   and T1024 for 1, 8, 51, 73 and 217 columns and 1, 4, 8 and 16 bands against the kernels; then the time
   step with `manual_benchmarking.jl gpu --hi-res` against the stored `gpu-nvidia` results. Gate: bands
   become the default on CUDA from the lowest resolution where the time step is faster; no configuration of
   the stored benchmarks may become slower by more than their spread. If the gain of the time step at T512
   is below 10 %, stop and report before going on.
4. AMDGPU and Metal through the GPU tests in the CI (Buildkite for AMDGPU, `CI_Metal_GPU.yml`), opt-in there.
5. Documentation, changelog, new `gpu-nvidia` benchmarks.

## Testing and verification

- `SpeedyTransforms/test/spectral_transform.jl` (CPU, with `--check-bounds=yes`): the transform with
  `legendre_bands = 1, 3` and more bands than orders against the default on the CPU, both directions, with
  and without `unscale_coslat`, Float32 and Float64 (to 1e-13), full, octahedral and HEALPix grids (an odd
  number of rings, a ring on the Equator), vectors, one and several layers, fewer layers than `S.nlayers`; the
  structure of the bands (moved from the Reactant tests); the defaults per architecture.
- `SpeedyTransforms/test/type_name_length.jl` keeps passing (the type parameter stays `Nothing` on the CPU by
  default).
- `SpeedyWeather/test/GPU/spectral_transform.jl` (CUDA and AMDGPU on Buildkite, Metal on GitHub): the banded
  transform against the CPU and against the kernels on the device, on views into a fused parent array as the
  model's variables are, and a short `PrimitiveWetModel` run with `legendre_bands > 0` without NaNs.
- `SpeedyWeather/test/reactant/test_transform.jl` unchanged in what it tests (the band code it calls moves).
- Performance as in phase 3, with the benchmark suite and its stored results as the reference; the
  `benchmark-regression` skill for T32 to T128.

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
- AMDGPU and Metal were only read in the source of NNlib. `rocBLAS.gemm_batched!` and `MPS.matmul!` may be
  slower relative to the kernels than cuBLAS is, and the Metal path falls back to one product per order if
  its operands are not plain arrays.
- The timings of the banded stage in "Background" contain an emulation, not the kernels of this plan.
- The estimates for the time step assume that the transform scales with the number of columns.
- No Float64 on Metal (as everywhere on Metal).

## Future work

- The Fourier stage: after this change it is most of the transform on the GPU architectures (72 % at T1024),
  and at T128 to T512 it alone takes longer than the whole transform on Reactant (0.28, 1.22 and 6.4 ms there
  and back). The truncated DFT in bands of rings with `NNlib.batched_mul!` is the candidate; it needs its own
  plan (memory of the matrices, CUDA graphs, where FFTs win again).
- The banded Legendre transform on the CPU with BLAS, if it turns out faster than the loops (it would need
  rules or a check for Enzyme).
- Recording the products into the CUDA graphs of the Fourier stage.
- The crossover to the `MatrixSpectralTransform` (T100 on GPUs today) may move.

## Open questions for the sign-off

1. NNlib as a hard dependency of SpeedyTransforms (as asked for), not three one-line methods in the existing
   extensions?
2. Default on for CUDA above the measured truncation, opt-in on AMDGPU and Metal until measured there?
3. Accept `legendre_bands > 0` on the CPU for the tests, without making it a default?
4. Its own pull request on top of `mg/reactant-precision` once that is merged?
5. The Fourier stage as a separate plan afterwards, or in this one?
