# Zonal-mean shift of the truncated DFT on Reactant (`dft_shift`)

> Status: **in progress**. Implemented as an opt-in keyword of `SpectralTransform` with tests and docs, uncommitted.

Date of initial draft: 2026-12-07

Base revision: 1574a08af78d95ec1fd4d96f86df1c1cf4868e60

## Originating prompt

> can you do the half-shift here in the repo as an optional option? Don't commit yet

## Revision log

> 2026-12-07: first draft, written with the implementation. Later the same day: the ring weights moved from a
> struct field to the extension after the Enzyme tests failed on the new `Vector{Float64}` field.

## Problem description

On Reactant the Fourier transform is a truncated DFT as batched matrix products. XLA's GEMM accumulates the
contraction sequentially in Float32, so the sum of a ring (its zonal mean, the order m = 0, up to 784 terms of
equal sign) carries 10-30 times the rounding error of an FFT's pairwise butterflies. The error is white in the
degree, larger than the true zonal-mean coefficients of a smooth field at high degrees, and re-enters the
tendencies every time step (the Laplacian of the transformed kinetic energy in the divergence tendency
amplifies it by l(l+1)). In the Jablonowski-Williamson test at T256L24 Reactant's zonal-mean difference to the
CPU was 15x CUDA's after one day. The investigation, the candidates and their accuracy and timing are in
`2026-12-04-reactant-zonal-difference.md`.

## Background

Any per-ring shift subtracted from the grid points before the product cancels exactly, provided the add-back
term (shift × row sum of the m = 0 row) is accurate. Of nine variants measured, subtracting half the sum of the
ring's first east-west pair from both points of every pair keeps the operand kernel XLA emits for the baseline
(`concat(add, subtract)` of the gathered points; a shift of the sums alone is rewritten by the optimizer into a
subtraction of two concatenations, a kernel 50 % slower) and costs +3 % (T256) / +2 % (T512) of the forward
transform on an H100, +0.9 % of a T256L24 time step; the inverse transform and the GEMM are untouched. With it
Reactant's zonal-mean error equals the CPU's in every degree band and the model-level drift is gone.

## Summary of changes

- `SpectralTransform`: keyword and field `dft_shift::Bool = false`. Unused on other architectures, like
  `full_precision`. (A first version also stored the ring weights as a `Vector{Float64}` field; that made
  Enzyme's activity analysis of the transform rules fail, `roots_activep (DFT_CONSTANT) != activep
  (DFT_DUP_ARG)`, so the extension computes them from the grid when it traces the transform instead.)
- `SpeedyTransformsReactantExt`: `bands_fourier_forward` (bands of rings with the east-west symmetry) subtracts
  half the first pair sum from both points of every pair and adds `shift × (pairs × weight)` back to the m = 0
  cosine coefficient in Float64, rounded once; `dft_fourier_forward` (`dft_bands = 0`) subtracts the ring's
  first point and adds `shift × (points × weight)` back to the real part of m = 0; `dft_shift_weights(S)` gives
  the ring's solid angle rounded to `NF`, as the matrices have it, from the grid. The baseline path is untouched.
- `show` of the transform mentions the shift.

## Testing and verification

- `SpeedyWeather/test/reactant/test_transform.jl`: with and without the symmetry, on the octahedral Gaussian
  and the OctaHEALPix grid (lone equator ring): agreement with the CPU transform in both directions, eagerly
  and compiled; a field constant along every ring has exactly zero coefficients for all orders m > 0 (its
  residuals are exactly zero) and the CPU's zonal mean.
- `SpeedyTransforms/test/spectral_transform.jl`: the option is stored and unused on the CPU.
- Timing with `step_experiment/transform_timing.jl` of the verification work directory, against the baseline.

## Documentation changes

`docs/src/speedytransforms.md`, a subsection "Accuracy of the zonal mean"; CHANGELOG entry (PR number to fill in).

## Known limitations

Off by default; the forward transform costs 2-4 % more with it. The dense path (`dft_bands = 0`) is covered
for correctness, its cost was not measured (grids with an odd number of longitudes only).

## Verification rerun (requested)

Once the option is accepted, the Jablonowski-Williamson and the transform round-trip verification are rerun with
Reactant as is and with the shift: the variant `reactant-gpu-shift` (`SpectralTransform(spectral_grid; dft_shift =
true)`, otherwise `reactant-gpu`) is in `SpeedyWeather/verification/variants.jl`, and the job scripts of the rerun
(JW T64L8 and T256L24, transform T32-T512 and T1024 at dealiasing 3, both variants, results next to the existing
ones) are in `/p/tmp/maxgelbr/code/claude_verification_2026-12-04/jobs/rerun_dft_shift/` (`submit_all.sh`); not
submitted.

## Future work

Whether to make it the default on Reactant once its cost on the paper's GPU is accepted.
