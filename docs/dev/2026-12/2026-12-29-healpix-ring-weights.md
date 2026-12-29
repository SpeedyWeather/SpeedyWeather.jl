# Corrected quadrature weights for the spectral transform on HEALPix grids

> Status: **in progress**. Revision 7, approved on 2026-12-29 (as revision 3, the additional runs as revision 7); implementation started.

Date of initial draft: 2026-12-29

Base revision: 791bda80eb997a94c6fbd82be1f055091b81138f

## Originating prompt

> Review the current notes and results evaluating the stability of SpeedyWeather on HEALPix grids. Then investigate the stability issues over long simulation times (~10 years). You may use the login node for short simulations of 1 simulated year or less, but otherwise use slurm. Use this repository as your staging area for writing scripts but trial fixes directly on the local SpeedyWeather.jl checkout using a standalone environment. Use Sonnet subagents wherever possible to write and modify code.

> Draft an implementation plan following the SpeedyWeather.jl conventions in the SpeedyWeather repo, adapted from the plan you have already.

## Revision log

- Revision 1: first draft, adapted from the plan of the stability investigation.
  Checking the trial weights on more grid sizes for this draft showed two defects, which the design below addresses: the default SVD fails for isolated sizes, and the maximum degree of 1.75 `nlat_half` is too high for `OctaHEALPixGrid` at high resolution.

> I would also suggest making the choice of quadrature in the SpectralTransform its own type (with config options, if needed) rather than a Symbol.

- Revision 2: `quadrature` is an `AbstractQuadrature` instead of a `Symbol`; the maximum degree is an option of the type.

> make sure to test at T8, T16, T32, T64, T128, T256, and T512

- Revision 3: tests and model runs cover T8 to T512.
  The proposed weights were checked offline at all seven resolutions (see "Accuracy from T8 to T512").

> Let's leave the default question for the review.

> The plan is approved. Proceed.

- Revision 4: the quadrature types add methods to the existing `get_quadrature_weights` and `get_solid_angles` of RingGrids instead of new functions `quadrature_weights` and `solid_angles`; the latter would clash with the local variable `solid_angles` in the constructor of `SpectralTransform`.

> Add those notes about Reactant compatibility to the plan.

- Revision 5: added "Reactant compatibility", on where the weights are computed and whether the QR decomposition can end up inside a traced function.

> should this be eps(NF)?

- Revision 6: corrected the statement that the model does not blow up, which does not hold for the default model at T32.
  Added the tolerance of the rank check, and the exports from SpeedyWeather, which revision 3 did not foresee.

> Submit the new runs and add them to the plan with references to the other issues and PRs

- Revision 7: added "Related issues and pull requests", which were only searched for after the implementation had started, and ten-year runs with the default model, the configuration that fails in [#1240](https://github.com/SpeedyWeather/SpeedyWeather.jl/pull/1240).

## Problem description

Models on `HEALPixGrid` and `OctaHEALPixGrid` develop unphysical winds and temperatures near the poles.
In a PrimitiveWet model at T128 on `HEALPixGrid(128)`, the wind reached 193 m/s and the temperature ranged from 15 K to 452 K within ten years, against 88 m/s and 156 K to 308 K on `FullGaussianGrid(96)`.
The daily wind maximum was poleward of 85˚ in 99% of the samples.
None of the runs with this setup (prescribed SST) gave NaN or Inf.
The default `PrimitiveWetModel` can blow up, however: at T32 with 8 layers on `HEALPixGrid(32)` it gave NaN or Inf on the first day, on the CPU and on the GPU.
With the corrected weights it completed 30 days on the CPU and 90 days on the GPU without NaN or Inf.
At T64 on `HEALPixGrid(64)` the default model completed 30 days with either weights, with temperatures of 108 K to 324 K (equal-area) and 194 K to 303 K (corrected) in daily samples.

The forward Legendre transform on these grids uses equal-area quadrature weights, which do not integrate the Legendre polynomials exactly.
Replacing only these weights removes the extremes, with everything else in the model unchanged.

## Related issues and pull requests

As of 2026-12-29:

- [#1240](https://github.com/SpeedyWeather/SpeedyWeather.jl/pull/1240) (open draft, "HEALPix quadrature weight optimization") overlaps with this plan.
  It also adds an `AbstractQuadrature` type, passed on as a type with the keyword `Quadrature`, with weights per ring (`RingQuadrature`), per order (`PerOrderQuadrature`), and per order and degree (`DenseQuadrature`), and changes the default `dealiasing` to 3.5.
- [#1315](https://github.com/SpeedyWeather/SpeedyWeather.jl/pull/1315) (open) adds `HEALPixPaddedGrid` and `OctaHEALPixPaddedGrid` with at least 20 longitudes on the rings near the poles, an idea from #1240.
- [#434](https://github.com/SpeedyWeather/SpeedyWeather.jl/issues/434) (open) reports blowups of the primitive equation models on `OctaHEALPixGrid` at low resolution.

`RingQuadrature` in #1240 also takes the smallest relative change to the equal-area weights that integrates the even Legendre polynomials exactly.
The difference is the maximum degree: about ``T`` there, against 1.75 `nlat_half` here, i.e. 224 at T128 and `dealiasing = 3`, where products need ``2T-2 = 254``.

#1240 reports these runs of the default `PrimitiveWetModel` at T128 over up to ten years:

| grid | `dealiasing` | quadrature | runs | NaN or Inf after |
| --- | --- | --- | --- | --- |
| `HEALPixGrid` | 3 | equal-area | 1 | 5.4 years |
| `HEALPixGrid` | 3.5 | equal-area | 4 | 4.9 to 6.1 years |
| `HEALPixGrid` | 3.5 | `RingQuadrature` | 1 | 5.1 years |
| `HEALPixGrid` | 3.5 | `PerOrderQuadrature` | 4 | 4.5 to 5.6 years |
| `HEALPixGrid` | 3.5 | `DenseQuadrature`, exact in latitude up to ``2T`` | 1 | 4.6 years |
| `OctaminimalGaussianGrid` | 3.5 | Gaussian | 1 | 4.9 years |
| `OctahedralGaussianGrid` | 2 | Gaussian | 1 | none in 10 years |

Its plan `2026-09-04-polar-ring-truncation.md` attributes the failure to the few longitudes on the rings near the poles, not to the quadrature over latitude.
Neither pull request reports a ten-year run on a padded grid.

The ten-year runs in this plan do not contradict these results, because they used another model setup, in which the equal-area weights did not give NaN or Inf either.
In one run of the default model with the current version, the weights proposed here did not fail within ten years, see "Results with the default model".

## Background

### The weights

The forward transform needs weights ``w_j`` on the latitude rings ``j`` with ``\sum_j w_j P_l(\sin\phi_j) = 2\delta_{l0}``.
For products of two polynomials up to the truncation ``T`` (1-based, highest degree ``T-1``), this has to hold for all ``l \leq 2T-2``.
Gaussian weights satisfy it on Gaussian latitudes; `equal_area_weights` only approximately.

The corrected weights are ``w_j = w^0_j (1 + \delta_j)``, with ``w^0_j`` the equal-area weights:

1. ``\delta_j`` is the same in both hemispheres, which makes all odd degrees exact.
2. All even degrees ``l = 0, 2, \dots, L`` are exact, i.e. ``L/2 + 1`` equations for `nlat_half` unknowns.
3. Of all solutions, take the one with the smallest ``\sum_j w^0_j \delta_j^2``.

This formulation was derived for this work and not taken from a publication; #1240 contains a similar one with a lower maximum degree.
The HEALPix software also distributes ring weights (Górski et al. 2005); how they are defined and how they compare to these has not been checked.

### The maximum degree ``L``

A larger ``L`` makes more products exact, but beyond a limit that depends on the grid the weights become very large and negative.
Range of ``w_j / w^0_j``:

| grid | `nlat_half` | ``L`` = 1.6 `nlat_half` | 1.75 | 1.85 | 1.9 |
| --- | --- | --- | --- | --- | --- |
| `HEALPixGrid` | 128 | 0.928 to 1.17 | 0.910 to 1.18 | 0.904 to 1.18 | 0.812 to 1.19 |
| `HEALPixGrid` | 512 | 0.928 to 1.17 | 0.910 to 1.18 | 0.904 to 1.18 | −41.7 to 43.9 |
| `HEALPixGrid` | 1536 | 0.929 to 1.17 | 0.911 to 1.18 | −0.197 to 2.2 | −1.3e9 to 1.2e9 |
| `OctaHEALPixGrid` | 128 | 0.963 to 1.14 | 0.940 to 1.16 | 0.841 to 1.17 | −18.8 to 20.8 |
| `OctaHEALPixGrid` | 512 | 0.964 to 1.14 | −5.14 to 6.53 | −4.8e10 to 5.0e10 | −3.0e11 to 3.0e11 |
| `OctaHEALPixGrid` | 1536 | 0.964 to 1.14 | −6.4e9 to 5.9e9 | −6.0e10 to 6.2e10 | −9.9e10 to 1.0e11 |

`OctaHEALPixGrid` is still well-behaved at 1.65 up to `nlat_half` = 1536 (0.956 to 1.15), but not at 1.7 from `nlat_half` = 1024 on.
Hence the defaults proposed here: 1.75 `nlat_half` for `HEALPixGrid` and 1.6 `nlat_half` for `OctaHEALPixGrid`, rounded down to an even degree.

With these defaults, all products are exact (``L \geq 2T-2``) from about `dealiasing = 3.6` on `HEALPixGrid` (T128: `nlat_half` = 150) and `dealiasing = 4` on `OctaHEALPixGrid` (T128: `nlat_half` = 160).
At `dealiasing = 3` the highest degrees remain approximate.

### The solver

The trial version solves the least-squares problem with `LinearAlgebra.svd`.
Its default algorithm (LAPACK's `gesdd`) threw a `LAPACKException` for `HEALPixGrid(248)` and `OctaHEALPixGrid(153)`, out of the 134 and 262 sizes tried.
A QR decomposition of the transposed system worked for all of them.
On `HEALPixGrid` its ``w_j/w^0_j`` agrees with an SVD to 4e-16, and it takes 0.04 s at `nlat_half` = 1024.

### Accuracy from T8 to T512

Computed with the default degrees and the QR solver proposed here, outside the package, in Float64 on the CPU at `dealiasing = 3`.
The quadrature error is the largest singular value, over all orders ``m``, of the difference between the identity and Legendre synthesis followed by analysis (latitudes only).
The round-trip error is the relative ``l_2`` error of random coefficients after a full synthesis and analysis, averaged over ten draws.

| | `HEALPixGrid` | | | | `OctaHEALPixGrid` | | | |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| | quadrature error | | round-trip error | | quadrature error | | round-trip error | |
| | equal-area | corrected | equal-area | corrected | equal-area | corrected | equal-area | corrected |
| T8 | 0.137 | 0.0030 | 0.0214 | 0.0069 | 0.101 | 0.0288 | 0.0167 | 0.0082 |
| T16 | 0.128 | 0.0309 | 0.0108 | 0.0057 | 0.094 | 0.0224 | 0.0078 | 0.0036 |
| T32 | 0.124 | 0.0213 | 0.0044 | 0.0027 | 0.091 | 0.0178 | 0.0031 | 0.0017 |
| T64 | 0.122 | 0.0198 | 0.0031 | 0.0014 | 0.090 | 0.0165 | 0.0023 | 0.0008 |
| T128 | 0.121 | 0.0198 | 0.0011 | 0.0008 | 0.089 | 0.0166 | 0.0007 | 0.0004 |
| T256 | 0.120 | 0.0196 | 0.0006 | 0.0004 | 0.088 | 0.0166 | 0.0004 | 0.0002 |
| T512 | 0.120 | 0.0196 | 0.0003 | 0.0002 | 0.088 | 0.0165 | 0.0002 | 0.0001 |

- The largest quadrature error is at ``m = 0``, except with corrected weights on `HEALPixGrid` at T8 (``m = 3``).
  It hardly decreases with resolution with either set of weights.
- For ``4 \leq m < T/2``, where the error is small with both, the corrected weights are often slightly less accurate, e.g. 0.0040 against 0.0019 on `HEALPixGrid` at T512.
- On `FullGaussianGrid` at `dealiasing = 2`, the quadrature error is at most 2e-12.
- All weights are positive, with ``w_j / w^0_j`` between 0.79 and 1.19.

### Results with the trial version

PrimitiveWet model with 8 layers, Float32 on GPU, prescribed SST climatology, default time step, one run per configuration.
Extremes are from daily samples over ten years.
Polar noise is the RMS deviation of ``u`` in the lowest layer from its zonal mean, poleward of 85˚; the high-degree share is the fraction of the squared vorticity coefficients in the highest 10% of degrees.
Both are means over the last five years.

| truncation | grid | weights | max wind [m/s] | temperature [K] | polar noise [m/s] | high-degree share |
| --- | --- | --- | --- | --- | --- | --- |
| T32 | `FullGaussianGrid(24)` | Gaussian | 88.5 | 163 to 304 | 8.27 | 0.0038 |
| T32 | `HEALPixGrid(32)` | equal-area | 115.2 | 108 to 328 | 14.24 | 0.0504 |
| T32 | `HEALPixGrid(32)` | corrected | 88.3 | 163 to 305 | 10.17 | 0.0073 |
| T32 | `HEALPixGrid(48)` | corrected | 89.3 | 165 to 305 | 8.68 | 0.0040 |
| T32 | `OctaHEALPixGrid(32)` | corrected | 90.0 | 165 to 304 | 9.58 | 0.0047 |
| T128 | `FullGaussianGrid(96)` | Gaussian | 88.2 | 156 to 308 | 8.73 | 0.00082 |
| T128 | `HEALPixGrid(128)` | equal-area | 192.6 | 15 to 452 | 19.55 | 0.0761 |
| T128 | `HEALPixGrid(128)` | corrected | 89.4 | 161 to 308 | 8.81 | 0.00088 |
| T128 | `HEALPixGrid(192)` | corrected | 89.6 | 157 to 308 | 9.14 | 0.00086 |
| T128 | `OctaHEALPixGrid(128)` | corrected | 88.7 | 163 to 308 | 8.78 | 0.00083 |

- All corrected runs used ``L`` = 1.75 `nlat_half`, also on `OctaHEALPixGrid`.
- `OctaHEALPixGrid(128)` with equal-area weights was only run for 90 days: 140.8 m/s, 45 K to 325 K.
- Polar noise increased over years 2 to 10 by more than twice the standard error of its linear trend in four of the six corrected runs, at most by 0.14 ± 0.03 m/s per year (`HEALPixGrid(192)`), and in neither Gaussian run.
  Many quantities were tested on single runs, so chance is not excluded.

### Results with the default model

Default `PrimitiveWetModel` with 8 layers at T128, Float32 on GPU, from 2000-01-01 over ten years, one run per configuration, with the trial version.
Extremes are from daily samples; polar noise and high-degree share are defined as above.

| grid | weights | NaN or Inf | max wind [m/s] | temperature [K] | polar noise [m/s] | high-degree share |
| --- | --- | --- | --- | --- | --- | --- |
| `FullGaussianGrid(96)` | Gaussian | none in 10 years | 97.8 | 166 to 310 | 7.60 | 0.00116 |
| `HEALPixGrid(128)` | equal-area | day 5 | | | | |
| `HEALPixGrid(128)` | corrected | none in 10 years | 96.3 | 159 to 310 | 7.74 | 0.00131 |

- Two repeats with equal-area weights on another GPU gave NaN or Inf on day 13.
  The failure after 5.4 years that #1240 reports for this configuration was therefore not reproduced; the model version differs.
- The annual mean of the mass-weighted mean of ``u \cos\phi`` stays between 6.0 and 6.4 m/s from the second year on with corrected weights, and between 5.9 and 6.3 m/s on the Gaussian grid.

The scripts and data of all these runs are not part of this repository.

## Summary of changes

### RingGrids

- `ring_weights(Grid, nlat_half; degree)` in `quadrature_weights.jl`: the corrected weights as defined above, for `HEALPixGrid`, `OctaHEALPixGrid`, and their full counterparts.
  Compared to the trial version, solve with a QR decomposition of the transposed system instead of an SVD.
  Throw an `ArgumentError` if `degree` is too high for the number of rings or if any weight is not positive.
  The system counts as rank deficient if the smallest diagonal element of ``R`` is not above `nlat_half * eps(Float64)` times the largest.
  The weights are always computed in `Float64`, so that the highest possible degree does not depend on the number format of the model.
- `default_ring_weights_degree(Grid, nlat_half)`: depends on the grid, 1.75 `nlat_half` for the HEALPix and 1.6 `nlat_half` for the OctaHEALPix grids, rounded down to an even degree.
- `get_quadrature_weights` and `get_solid_angles` do not change: they are also the cell areas, e.g. in `diffusion_stencil`.

### SpeedyTransforms

A new file `quadrature.jl` makes the quadrature its own type, similar to `AbstractLegendreShortcut`, but passed on as an instance because it can have options:

```julia
"""Quadrature over the latitude rings for the forward Legendre transform."""
abstract type AbstractQuadrature end

"""Quadrature weights of the grid, see `RingGrids.get_quadrature_weights`."""
struct GridQuadrature <: AbstractQuadrature end

"""Equal-area weights of the HEALPix grids corrected to integrate the Legendre polynomials
exactly up to `degree`, see `RingGrids.ring_weights`."""
@kwdef struct RingWeightsQuadrature <: AbstractQuadrature
    "maximum degree integrated exactly, `nothing` for the default of the grid"
    degree::Union{Nothing, Int} = nothing
end

# every quadrature defines the weights per ring, pole to pole, that sum up to 2
RingGrids.get_quadrature_weights(::GridQuadrature, Grid, nlat_half) = get_quadrature_weights(Grid, nlat_half)
```

- `get_quadrature_weights(::RingWeightsQuadrature, Grid, nlat_half)` calls `RingGrids.ring_weights` and throws an `ArgumentError` for grids outside the HEALPix family.
- `get_solid_angles(quadrature, Grid, nlat_half)` is ``2\pi w_j / N_j``, with a method for `GridQuadrature` that returns `get_solid_angles(Grid, nlat_half)`, so that the default stays bitwise identical.
- `SpectralTransform` and `MatrixSpectralTransform` get the keyword `quadrature::AbstractQuadrature = GridQuadrature()`.
- `SpectralTransform` stores it in the field `quadrature::AbstractQuadrature`, as the Reactant extension needs it to recompute the weights on the host.
  The field is not a type parameter, for the same reason as `LegendreShortcut`'s: the type name is close to a length limit (`test/type_name_length.jl`).
  It is only read when constructing or tracing a transform, never in a kernel.
- `SpeedyTransformsReactantExt.jl`: `dft_shift_weights` uses `get_solid_angles(S.quadrature, …)`.
- `show` prints the quadrature if it is not the default.
- Remove the trial `Symbol` keyword and `quadrature_solid_angles`.

Usage:

```julia
spectral_grid = SpectralGrid(truncation = 128, Grid = HEALPixGrid, dealiasing = 3)
spectral_transform = SpectralTransform(spectral_grid, quadrature = RingWeightsQuadrature())
model = PrimitiveWetModel(spectral_grid; spectral_transform)
```

### Reactant compatibility

The QR decomposition does not have to be compatible with Reactant in general.
Its only inputs are the grid type, `nlat_half`, and the degree, which are all known before compilation, and it never works on model data.
The weights are computed once, in `Float64` on the host, when the `SpectralTransform` is constructed; the time steps only read `solid_angles`.

The exception is the Fourier transform with one dense matrix (`dft_bands = 0`) and `dft_shift = true`.
There, `dft_shift_weights` in the Reactant extension recomputes the weights while the transform is traced, once per compilation, because `solid_angles` is a device array by then.
The QR decomposition then runs inside the traced function.
It should only see plain arrays and end up as a constant.
Reactant intercepts some function calls during tracing, but the test below passes for the dense layout, so this does not affect the QR decomposition.
With the equal-area weights this was no concern, as they only need simple arithmetic.

- Test: `SpeedyWeather/test/reactant/test_transform.jl` compares `RingWeightsQuadrature()` with the CPU for the default, banded, and dense layouts, compiled and not compiled.
  The dense layout covers the exception.
- Fallback if it fails: store a host copy of the weights when the transform is constructed, and let `dft_shift_weights` read it.
  This would also remove the only place that computes the weights a second time.

### SpeedyWeather

`GridQuadrature` and `RingWeightsQuadrature` are exported.
No other source changes: the models already accept `spectral_transform`, and `set!` on a simulation passes on the transform of the model.

### Versions and changelog

- RingGrids: `1.0.3+DEV` → `1.1.0-DEV`; SpeedyTransforms (new public types): `1.1.0+DEV` → `1.2.0-DEV`.
- Compat: `RingGrids = "1.1"` in SpeedyTransforms and `SpeedyTransforms = "1.2"` in SpeedyWeather.
- One line in `CHANGELOG.md` under `## Unreleased`.

### Decision for the review

Should `RingWeightsQuadrature` become the default on the HEALPix grids?
This plan keeps it optional: the default changes the results of every model on these grids (a breaking change), and the evidence is one run per configuration with one model setup.

## Testing and verification

Unit tests:

- `RingGrids/test/quadrature_weights.jl` (new, added to `runtests.jl`; replaces the trial testset in `SpeedyTransforms/test/spectral_transform.jl`):
  - Weights are positive, symmetric, sum up to 2, and are exact for all even degrees up to the default, at `nlat_half` = 8, 16, 32, 64, 128, 256, and 512 (T8 to T512 at `dealiasing = 3`).
  - Also `HEALPixGrid(248)` and `OctaHEALPixGrid(153)`, which fail in the trial version, as does `OctaHEALPixGrid(512)`.
  - `ArgumentError` for a degree that is too high.
- `SpeedyTransforms/test/spectral_transform.jl` (adapted from the trial testset):
  - The default has the same solid angles as before.
  - The quadrature error at ``m = 0`` with `RingWeightsQuadrature()` is at rounding error at T32 and `nlat_half` = 48, where all products are integrated exactly.
  - The quadrature error at ``m = 0`` is less than a third of that with equal-area weights at T8, T16, T32, T64, and T128, at `dealiasing = 3`.
    T256 and T512 are left to the verification below to keep the unit tests short.
  - The option `degree` is passed on, and Gaussian grids throw an `ArgumentError`.
- `SpeedyTransforms/test/matrix_transform.jl`: `MatrixSpectralTransform` agrees with `SpectralTransform` for `RingWeightsQuadrature()`.
- `SpeedyWeather/test/reactant/test_transform.jl`: `RingWeightsQuadrature()` on `HEALPixGrid`, compared to the CPU, for the default, banded, and dense layouts.

Test suites to run: RingGrids and SpeedyTransforms (CPU), the transform tests on CUDA, Reactant, and the Enzyme tests of the transform.
Of these, the trial version only passed `spectral_transform.jl`, `matrix_transform.jl`, and `diffusion_stencil.jl`, plus a comparison of GPU and CPU at T32; Reactant and Enzyme were not run.
With the final code, the RingGrids and SpeedyTransforms suites (including Enzyme) and `SpeedyWeather/test/reactant/test_transform.jl` pass, the latter also for the dense layout; CUDA was not run.

Verification with the final code, at T8, T16, T32, T64, T128, T256, and T512:

- Transform: repeat the table in "Accuracy from T8 to T512" with the package instead of the external script, in Float64 and Float32, on CPU and GPU.
- Model: 90-day PrimitiveWet runs with corrected and with equal-area weights on `HEALPixGrid` and `OctaHEALPixGrid` at `dealiasing = 3`, and on `FullGaussianGrid` at `dealiasing = 2`.
  So far only T32 and T128 were run.
- Ten years: `OctaHEALPixGrid(128)` at T128, because its lower default degree changes the weights.
  On `HEALPixGrid` the QR solver changes ``w_j/w^0_j`` by at most 4e-16, so the ten-year runs above stay representative.
- Done with the trial version: ten years with the default `PrimitiveWetModel` at T128 with 8 layers, as in #1240: `HEALPixGrid(128)` with equal-area and with corrected weights, and `FullGaussianGrid(96)`, one run each.
  They use the trial version, whose weights on `HEALPixGrid` are the same up to 4e-16.
  The runs of #1240 used an older version of the model (SpeedyWeather 0.22.1+DEV), so its equal-area result has to be reproduced first.
  Besides NaN or Inf, compare the mass-weighted mean of ``u \cos\phi``, as #1240 describes an increase in angular momentum before the failure.

Criteria for the model runs with corrected weights:

- No NaN or Inf.
- Wind and temperature extremes comparable to `FullGaussianGrid` at the same truncation.
- At T32 and T128, polar noise over 90 days not clearly above the 5.3 to 6.3 m/s of the trial (4.6 to 4.9 m/s on Gaussian grids).
  At the other resolutions there is no reference yet, so compare to `FullGaussianGrid` only.
  On coarse grids few or no rings lie poleward of 85˚; use the rings closest to the poles there.

No benchmarks are planned: only the values of `solid_angles` change, not the transform kernels.

## Documentation changes

- `docs/src/speedytransforms.md`: a section on the quadrature weights with the definition above, the available quadratures, and how to define a new one, next to the description of the Legendre transform.
- `docs/src/grids.md`: a note in the HEALPix and OctaHEALPix sections on the inexact equal-area quadrature, its effect at the poles, and how to use `RingWeightsQuadrature`.
- Docstrings of the new types and functions, and of the `quadrature` keyword.

## Known limitations

- Highest degrees: products are only fully exact with `dealiasing` of about 3.6 (`HEALPixGrid`) or 4 (`OctaHEALPixGrid`) and more.
  At T32, `HEALPixGrid(32)` with corrected weights still has about twice the high-degree share of the Gaussian grid.
- Not tested in a model below `dealiasing = 3`, which includes the default `dealiasing = 2`.
- Longitude: the weights only correct the integration over latitude, not the errors from few points per ring, which #1240 identifies as the cause of the failure after about five years.
- Two global means: the ``l = m = 0`` coefficient is no longer the area-weighted mean over the grid cells, as used by `get_solid_angles`.
  Surface pressure trends in the ten-year runs were similar to the Gaussian grids (at most 0.0044 hPa per year in magnitude).
- `set_vordiv!` called without a transform creates a default `SpectralTransform`, i.e. with the weights of the grid.

## Future work

- Make `RingWeightsQuadrature` the default on the HEALPix grids, if not decided in the review.
- Compare with the ring weights distributed with the HEALPix software.
- Repeat the ten-year runs as an ensemble to test the trend in polar noise.
