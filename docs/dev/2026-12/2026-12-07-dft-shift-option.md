# Zonal-mean shift of the truncated DFT on Reactant (`dft_shift`)

> Status: **completed** (implementation, tests, docs, timing; committed by the user as a2b2bec9a, 23a83e058, e065336f1). The verification rerun with both Reactant variants is prepared, not submitted.

Date of initial draft: 2026-12-07

Base revision: 1574a08af78d95ec1fd4d96f86df1c1cf4868e60

## Originating prompt

> can you do the half-shift here in the repo as an optional option? Don't commit yet

## Revision log

> 2026-12-07: first draft, written with the implementation. Later the same day: the ring weights moved from a
> struct field to the extension when the Enzyme tests failed (which turned out to be pre-existing on Julia 1.12).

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
  `full_precision`. (A first version also stored the ring weights as a `Vector{Float64}` field. Four Enzyme
  `test_forward` cases of the SpeedyTransforms suite then failed with `roots_activep (DFT_CONSTANT) != activep
  (DFT_DUP_ARG)`; a clean checkout of the base revision fails the same four with this environment, Julia 1.12.2
  and the Enzyme the resolve picked, so the failure is pre-existing and not the field's. The weights moved to
  the extension anyway: one Bool is all the struct needs.)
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
  residuals are exactly zero) and the CPU's zonal mean. Run on the login node's A40 with the benchmark
  environment (the reactant test environment pins a Reactant revision that no longer exists upstream): the new
  testsets pass (10/10 each); the file's only failures are pre-existing on an NVIDIA GPU, the `full_precision =
  false` cases and the dense `MatrixSpectralTransform`, which the file expects to match the CPU at 1e-5 as they
  do on Reactant's CPU backend (TF32 gives 5e-4 here).
- `SpeedyTransforms/test/spectral_transform.jl`: the option is stored and unused on the CPU. The suite passes
  (4138 of 4142) except four Enzyme `test_forward` cases that fail identically on a clean checkout of the base
  revision with Julia 1.12.2 and Enzyme 0.13.146 (the AD tests are meant for Julia 1.10; a run on 1.10 by the
  parallel session is pending).
- Timing with `step_experiment/transform_timing.jl --dft-shift` of the verification work directory against the
  baseline, H100 (job 3869744, K = 217, two runs each, median of 20 blocks of 10 calls): T256 grid→spectral
  1.656 / 1.654 ms baseline against 1.708 / 1.704 ms (+3.1 %), spectral→grid 1.905 / 1.902 unchanged; T512
  grid→spectral 9.217 / 9.213 against 9.406 / 9.402 (+2.1 %), spectral→grid 14.317 / 14.310 unchanged; JW T256L24
  time step 4.01 against 4.05 ms (+1 %, rough: the synchronisation does not always cover the whole step). The
  numbers of the override's `shift_host` variant, so the implementation reproduces the measured cost. On the
  login node's A40 (committed version, `transform_timing.jl` and `--dft-shift`): T256 grid→spectral 6.850
  against 7.140 ms (+4.2 %), T512 43.127 against 43.782 ms (+1.5 %), inverse unchanged, JW time step 21.62
  against 21.79 ms (+0.8 %).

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
