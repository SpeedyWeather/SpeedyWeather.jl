# Zonal-mean difference of Reactant GPU to the CPU in the Jablonowski-Williamson test

> Status: **completed; the fix is in the repository as the `dft_shift` option of `SpectralTransform` (2026-12-07-dft-shift-option.md), and the JW rerun with it shows the zonal-mean drift gone (day 9, T256L24: vorticity 2.9x the noise floor instead of 4.1x, CUDA 1.8x; the day-5 jump 1.6x instead of 11x)**. Cause identified and the fix found and validated: subtracting half the ring's first pair sum from both points of every east-west pair before the truncated-DFT product and adding it back to m = 0 (`shift_host`) gives Reactant the CPU's zonal-mean accuracy, removes the model-level drift, and costs +3 % (T256) / +2 % (T512) of the forward transform on the H100 (+4 % / +1.4 % on the A40; +0.9 % of a time step), the inverse transform and the GEMM untouched; the single-subtraction form is free on the A40 but +8 % at T256 on the H100. Not slower than the baseline was the goal; this is the closest of nine variants, the rest of the gap sits in one fused kernel. Reactant's truncated-DFT matrix products accumulate the ring sums (the zonal-mean Fourier coefficient, up to 784 terms of equal sign) sequentially in Float32, with 30x the rounding error of an FFT's pairwise butterflies. That white noise in all zonal-mean spectral coefficients is 10x larger than the true high-degree zonal-mean coefficients of the smooth JW fields, is re-injected in every tendency every time step, and drives the persistent zonal-mean drift. Confirmed by measurement on all three backends and by a CPU emulation that reproduces the measured error levels; the orography, the initialisation constants and the initial state are ruled out by substitution. Fix candidates emulated: subtracting a tree-reduced ring mean before the DFT, or Float64 accumulation, both restore FFT accuracy. Candidate (a), as an override of the Reactant extension's `bands_fourier_forward`, brings the one-day zonal-mean difference of the T256L24 JW run from 15x CUDA's to 0.7x CUDA's (vorticity, lowest layer) with the eddy part unchanged.

Date of initial draft: 2026-12-04

Base revision: dbdf82d91 (branch `mg/verification`)

## Originating prompt

> Try to find possible cause for the significant zonal structure in the Reactant GPU - CPU difference in the Jablonowski test case

> write a markdown for this investigation and continue to update it

## Revision log

> 2026-12-04: first draft with the analysis of the existing T256L24 and T64L8 runs
> (`/p/tmp/maxgelbr/code/claude_verification_2026-12-04/results/`, the runs of the verification
> write-up, initial state copied from the CPU), the hypotheses considered, and the step-level experiment.
>
> 2026-12-04 17:30: orography hypothesis added after reading `geopotential!` (the grid orography enters the
> lowest-layer geopotential directly). A first perturbation test of the *spectral* surface geopotential was
> discarded: that field is not used by the dynamics.
>
> 2026-12-04 22:00 (session resumed): results of the perturbation run, the step-level experiment (CPU, Reactant, CUDA),
> the dumps of the model constants and the transcendental tests added; orography hypothesis refuted; new findings
> on the initialisation constants and the step-1 tendencies. Scripts of this investigation are in the work directory
> `/p/tmp/maxgelbr/code/claude_verification_2026-12-04/` (`step_experiment/`, `orography_perturbation/`,
> `analysis_scripts/`).
>
> 2026-12-05 00:30: fix (a) validated at the model level (one-day run with the override, compared with the CPU, CUDA
> and Reactant as is); the stage-1 comparison extended to the transformed products, which shows the kinetic energy
> carrying the zonal-mean noise and the Laplacian of the divergence tendency amplifying it; the transform timing
> redone with a device synchronisation after the first measurement turned out to be dominated by the host read used
> to wait for the device (identical 95 ms at T256 and T512).
>
> 2026-12-05 afternoon to 2026-12-07: the Float64 fix measured 53 % slower at T256; variants (`FOURIER_FIX` in
> `fourier_fix_reactant.jl`) measured for accuracy and time; XLA's optimized HLO compared to find the cost (a
> concatenate rewrite by the optimizer); the half-shift and finally the single-subtraction variant `shift_one`
> found within noise of the baseline on the A40; model-level runs with `shift_host` and `shift_one`; H100 timing of
> the variants (jobs 3835604, 3866203). Status set to completed as an investigation.

## Problem description

The verification write-up (`2026-12-04-dycore-verification-jw.md`) found that at T256L24 the Reactant
GPU run differs from the CPU reference by a zonally symmetric pattern (zonal order m = 0 holds 100 % of
the difference power in the lowest-layer vorticity at day 1), 20 times the noise floor, established
within the first day and then flat (e-folding 14 days against 2.9 days for the noise floor), largest in
the tropics, at degrees 32-127. CUDA.jl and the perturbed CPU runs show no such pattern. Already ruled
out there: TF32 in matrix products, the accuracy of the implicit operator's inverse (Gauss-Jordan on
Reactant), the one-way transform error on random or zonal input.

The question here is what mechanism produces a *zonal-mean* difference of this size.

## Background

What differs between the Reactant GPU and the CPU/CUDA paths in this configuration:

- **Transforms.** Reactant uses a truncated DFT as batched matrix products in 4 bands of latitude
  rings (east-west symmetric pairs) and the Legendre transform in 4 bands of orders, both as
  `dot_general` in full precision (`SpeedyTransforms/ext/SpeedyTransformsReactantExt.jl`). CPU: FFTW
  plus Legendre loops; CUDA: cuFFT plus the Legendre kernel in 4 bands. At T64L8 Reactant has 1 DFT and 1
  Legendre band.
- **Kernels.** All KernelAbstractions kernels (vertical integration, vertical velocity, vertical
  advection, implicit correction, ...) are raised to StableHLO and compiled by XLA
  (`raise = true`), which may fuse, reorder or turn loops into reductions. CUDA runs the same kernels
  as compiled by CUDA.jl, with the same loop order as the CPU.
- **Implicit solver.** Operators rebuilt every step in traced code and inverted by Gauss-Jordan without
  pivoting (`invert_S_gauss_jordan!`); the CPU/CUDA use pivoted LU once per time-step change. The
  reference temperature is isothermal (300 K) by default, so the operators are the same deterministic
  function of Δt on all backends.
- **Leapfrog start and clock.** Branch-free on a traced clock (`time_step(::Leapfrog, clock)`,
  `prognostic_step`), the same values as on the CPU.

## Structure of the difference (existing runs)

Measured with `zonal_structure.jl` and `own_zonal_std.jl` (scratch scripts, to be moved to
`SpeedyWeather/verification/jw/analysis/`) on the T256L24 and T64L8 results: per latitude ring the
difference to the CPU is split into its zonal mean and the eddy (deviation from the ring mean) part,
each as area-weighted rms over |lat| < 30°, 30-60°, > 60°.

**Lowest-layer vorticity, T256L24, day 1** (s⁻¹):

| run | zonal rms tropics / midlat / polar | eddy rms tropics / midlat / polar |
|---|---|---|
| cpu_seed1 (noise floor) | 8.7e-10 / 1.4e-9 / 9.8e-10 | 5.5e-10 / 1.1e-9 / 7.9e-10 |
| cuda | 1.2e-9 / 2.6e-9 / 1.2e-9 | 9.9e-10 / 1.4e-9 / 9.1e-10 |
| reactant-gpu | **3.6e-8 / 1.8e-8 / 8.7e-9** | 1.7e-9 / 2.2e-9 / 1.2e-9 |

- Reactant's eddy part is at the level of CUDA and the noise floor. Only the zonal-mean part is
  larger: 30x in the tropics, 7x in midlatitudes, 7x at the poles.
- Over time (tropics, zonal rms): 3.6e-8 (day 1), 3.9e-8 (day 2), 4.0e-8 (day 5), 2.9e-8 (day 9):
  established within day 1, then flat.
- Meridional scale: the rms of the second difference along latitude is 0.9 times the rms of the
  profile itself (white ring-to-ring noise would give about 2.4, the noise floor and CUDA give
  1.2), i.e. a scale of about 6 rings (3°), consistent with degrees 32-127.
- Hemispheric symmetry: the zonal-mean vorticity difference is antisymmetric about the equator
  (correlation -0.8), as a symmetric mechanism acting on the hemispherically symmetric JW state.

**Temperature and surface pressure, T256L24, day 1**: the lowest-layer temperature has the same
signature: zonal rms in the tropics 3.5e-4 K (Reactant) against 5.0e-5 (noise floor) and 6.4e-5 (CUDA),
eddy parts 6.5e-5 / 3.5e-5 / 5.3e-5; Reactant's profile is smoother than the others' white ring noise
(roughness 1.0 against 1.8-2.8). The logarithm of surface pressure is barely affected: all runs differ by
1-2 ulp (Float32 ulp of ln(10⁵) is 9.5e-7), Reactant 1.0e-6 zonal in the tropics against 5-6e-7, 2.3e-6
at the poles against 4-5e-7.

**T64L8** (vorticity, day 1): the same signature at smaller amplitude. Reactant's zonal rms in the tropics
7.4e-10 against 1.5e-10 (noise floor) and 1.7e-10 (CUDA), eddy parts 3.0e-10 / 1.4e-10 / 2.2e-10. So the
mechanism is not specific to the 4-band transforms of T256; it is 4-5x there and 30x at T256L24.

**How zonally symmetric is each run's own state?** At day 0 the lowest-layer vorticity varies along a ring
by about 1e-13 (relative 1e-7, rounding) on all backends, with no bit-constant rings in the tropics on any
of them; at day 1 by 4.2e-9 on all (gravity waves from the perturbation). So Reactant does not keep the
rings bit-identical, and a strict "rounding errors coherent along the ring on Reactant only" mechanism is
ruled out.

## Hypotheses

Considered so far, with the evidence:

1. ~~Rounding of the m = 0 Fourier coefficient for large-mean fields~~: one-way transform probe of the
   parallel session, Reactant's m = 0 error 1.0-1.3x the CPU's (verification write-up).
2. ~~Rounding errors perfectly coherent along bit-identical rings on Reactant~~ (would give exactly the
   √nlon ≈ 28 of the tropics at T256): rings are not bit-identical on any backend (above).
3. ~~A fixed, zonally symmetric difference in the lower boundary: the orography.~~ The dynamics use the grid
   orography directly (`geopotential!`), computed once by a kernel with `sin`, `cos` and integer powers of the
   latitude (`ZonalRidge`), never copied from the CPU. Measured: the orography differs from the CPU's by up to
   1e-4 m (1020 ulp, rms 79 ulp; the formula cancels and amplifies the 1-ulp differences of the GPU's `sin`/`cos`),
   but **identically on CUDA and Reactant** (both use libdevice `__nv_sinf`/`__nv_cosf`, bitwise the same
   orography), and CUDA shows no zonal signature. Refuted twice more by CPU runs (`orography_perturbation/`):
   with every ring of the orography multiplied by 1 + 1e-7 ξ (rms 1.7 ulp) and with Reactant's actual orography
   substituted, the day-1 and day-2 differences to the CPU reference are at the noise floor (tropical zonal-mean
   vorticity 6-7e-10 against 9e-10 for the perturbed-vorticity run).
4. **Initialisation constants that differ on Reactant** (dumps of all array fields of the model components,
   `step_experiment/dump_model_arrays.jl`, `compare_dumps.jl`). XLA's Float32 division on the GPU is not correctly
   rounded (max 0.67 ulp against 0.49 on the CPU; 1 ulp off in 6 of 24 layers, `xla_log_division.jl`), and
   `R_dry * log(σ_half / σ_full)` for ratios near 1 amplifies that to 286 ulp in the two lowest layers of
   `Δp_geopot_full`/`Δp_geopot_half` (relative 2e-5 of the lowest layer's hydrostatic thickness; `log(x) - log(y)`
   would reduce it to 16 ulp). CUDA's constants match the CPU's to 0-1 ulp. The consequence is a zonally symmetric
   (T(φ) × 3.4e-5 = 1e-2 m²/s²) offset of the lowest-layer geopotential and of all layers above, and the same relative
   difference in the implicit operator R. All array fields of the model components compared (`compare_dumps.jl`): the
   adiabatic-conversion constants, the geometry (σ levels, latitudes, cos factors) and the transform constants are
   bitwise equal; besides `Δp_geopot_*` only the horizontal-diffusion coefficients differ (explicit `expl`,
   `expl_div` up to 9 ulp, rms 3.5; implicit `impl`, `impl_div` up to 4 ulp), the orography (above) and the unused
   spectral surface geopotential. The **initial state** computed by `set!` on Reactant also differs zonally from the
   CPU's: lowest-layer temperature by 4.5e-4 K rms (20 ulp, max 97), vorticity by 3e-12 s⁻¹, with about half of the
   difference power at degrees above 128 (CUDA: 2.7 ulp rms). Whether these constants and the initial state explain
   the tendency differences below is being tested (CPU step experiment with all of them substituted).
5. **Traced arithmetic of the time step: the Fourier transform as a matrix product** (confirmed, see
   "Rounding noise of the transform in the zonal mean"). The substitution of all constants and the initial state does
   not remove the step-1 difference; the transform measurement and the emulation identify the sequential Float32
   accumulation of the ring sums in the truncated DFT as the source.

### Step-level experiment: findings

`step_experiment/` (`step_experiment.jl`, `step_analysis.jl`, `extra_degree_check.jl`): T256L24, `time_step!` step by
step on CPU, Reactant GPU (login-node A40) and CUDA, each from its own initial state; snapshots after steps 0-4, 6, 12,
24, 72, 145, 289 (= day 1). Differences to the CPU per variable, layer and zonal order m (rms over the m = 0 and the
m > 0 coefficients separately, relative to the CPU's rms of the same set; "field" is the CPU's rms over all
coefficients). Scaled units (vorticity and divergence times the radius).

Final spectral tendencies of step 1 (the Euler step), lowest layer:

| tendency | CPU rms (m=0 / m>0) | Reactant diff m=0 / m>0 | CUDA diff m=0 / m>0 |
|---|---|---|---|
| divergence | 12.8 / 3.9 | **54 (4.2x) / 0.54 (0.14x)**, 97 % m=0 | 6.4 (0.5x) / 0.68 (0.17x), 26 % m=0 |
| temperature | 0.024 / 0.40 | **0.16 (6.7x) / 0.0015**, 98 % m=0 | 0.020 (0.84x) / 0.0019, 30 % m=0 |
| vorticity | 0.27 / 3.1 | 0.0035 (0.013x) / 0.00067 | 0.0005 (0.002x) / 0.00055 |

and in the top layer the Reactant divergence-tendency difference is 1692 against a CPU m=0 rms of 104 (16x); CUDA
114 (1.1x). The Reactant difference sits at degrees 128-257 (94 % of its power in the lowest layer; the extra degree
l = lmax+1 is zero on all backends, `extra_degree_check.jl`), even degrees dominating. So from the identical
(to 1e-6) initial state, Reactant's zonal-mean divergence and temperature tendencies at the highest degrees are
several times different from the CPU's; CUDA's differ by about half their size, without preference for m = 0.
(The zonal-mean high-degree divergence tendency of the CPU itself, 12.8, is larger than its m > 0 part, i.e. the
balanced zonal state produces a strong high-degree zonal divergence tendency that the diffusion and the implicit
correction damp every step.)

State differences: the lowest-layer zonal-mean vorticity difference grows from step 1 on, roughly linearly in time
over the first hours (rms of the m = 0 coefficients: 4.8e-6 at step 1, 2.1e-5 at step 2, 1.4e-4 at step 3, 8.6e-4
at step 6, 1.9e-3 at step 12, 4.5e-3 at step 24, 1.4e-2 at step 72, 2.0e-2 at step 145, 4.4e-2 at step 289),
reaching the 2.7e-8 s⁻¹ grid zonal-mean rms of the verification runs at day 1; CUDA reaches 3.0e-3 at step 289
(15x less). The zonal-mean divergence difference saturates within hours at 2-6x the CPU's zonal-mean divergence.
The high-degree part of the temperature difference decays within the day on both backends.

## Tests

### Orography perturbed per ring and substituted on the CPU (hypothesis 3): no signature

`orography_perturbation_run.jl` (work directory `orography_perturbation/`): the CPU run of the
verification with only the grid orography perturbed after `initialize!(model)`, every latitude ring
multiplied by `1 + 1e-7 ξ_j` (ξ standard normal, seed 1; rms 1.7 ulp of Float32), 2 days, results as
`cpu_orography_seed1` next to links to the CPU reference. Result: no signature (vorticity zonal-mean rms in the tropics 6.9e-10 at day 1, 9.5e-10 at day 2, against
8.7e-10 / 1.1e-9 for the perturbed-vorticity run; temperature likewise). `substitute_run.jl` with Reactant's actual
orography (from the dumps, relative change 1.9e-7): 6.1e-10 / 1.3e-9, also the noise floor.

### CPU step experiment with Reactant's constants and initial state (hypothesis 4): not the cause

`step_experiment.jl cpu --constants dumps/reactant-gpu.jls --initial-state results/reactant-gpu/step_0.jls`:
every array of the model components geometry, geopotential, adiabatic conversion, horizontal diffusion and orography
replaced by Reactant's values, then the scaled spectral state replaced by Reactant's step 0 and transformed to the
grid. Compared with the Reactant snapshots at steps 1-289: if the step-1 tendency difference drops to CUDA's level,
the constants are the cause; if it stays, the traced time step is. Self-test passed: with the CPU's own dumps the
substitution reproduces the plain CPU run bitwise (steps 1-3, all saved arrays).

Result: **the difference stays in full.** With the spectral state at step 0 bitwise identical and all constants
Reactant's, the step-1 divergence tendency of Reactant still differs by 3.8x the CPU's zonal-mean rms in the top layer
(1609 against a CPU m=0 rms of 419; lowest layer 1.26x), the temperature tendency by 3.6x, 99 % m = 0, at
degrees 128-257; the m > 0 differences are 4-9 % as before. At day 1 the lowest-layer zonal-mean vorticity difference
is 0.162 (grid rms, scaled) against 0.169 without the substitution. Neither the initialisation constants nor the
initial state contribute measurably; the cause is in the arithmetic of the traced time step (hypothesis 5).

### Rounding noise of the transform in the zonal mean (hypothesis 5): found

`transform_m0_noise.jl` / `transform_m0_analysis.jl`: the CPU's own grid fields of the JW state (lowest-layer
temperature, u, vorticity; the orography) transformed grid→spectral in Float32 on each backend, errors against a
Float64 CPU transform, rms over the m = 0 coefficients per degree band and over all m > 0 coefficients:

| field (rms of the true m=0 coefficients at l 128-191 / 192-256) | backend | m=0 error l 0-31 / 32-127 / 128-191 / 192-256 | m>0 error |
|---|---|---|---|
| temperature (7.9e-6 / 9.7e-6) | CPU | 3.7e-5 / 4.6e-6 / 3.6e-6 / 4.7e-6 | 2.4e-7 |
| | CUDA | 6.4e-6 / 8.5e-6 / 9.7e-6 / 1.1e-5 | 2.3e-7 |
| | **Reactant** | **1.3e-4 / 1.2e-4 / 1.2e-4 / 1.1e-4** | 2.8e-7 |
| u (5.9e-7 / 8.9e-7) | CPU | 7.5e-7 / 1.0e-7 / 7.8e-8 / 9.7e-8 | 4.7e-9 |
| | CUDA | 1.7e-7 / 2.9e-7 / 2.2e-7 / 1.6e-7 | 3.9e-9 |
| | **Reactant** | **1.5e-6 / 1.2e-6 / 1.9e-6 / 1.1e-6** | 5.6e-9 |
| vorticity (1.2e-3 / 4.6e-4) | CPU | 1.6e-6 / 2.5e-7 / 2.5e-7 / 2.2e-7 | 1.2e-8 |
| | CUDA | 7.2e-7 / 4.7e-7 / 4.4e-7 / 4.6e-7 | 1.1e-8 |
| | **Reactant** | **4.1e-6 / 3.0e-6 / 4.5e-6 / 4.2e-6** | 1.3e-8 |

Reactant's error in the zonal-mean coefficients is 10-30 times the CPU's and 4-10 times CUDA's, flat over the
degrees (white), for every field; its m > 0 error is the same as the other backends' (1.0-1.2x). For the
temperature, Reactant's zonal-mean error (1.2e-4, one ulp of the l = 0 coefficient 1027) is **ten times larger
than the true zonal-mean coefficients at degrees above 128** (8e-6 to 1e-5): on Reactant these coefficients are
pure noise, on the CPU they are accurate to about 50 %. This is the step-1 tendency difference: the high-degree
zonal-mean tendencies of the smooth balanced state are their own transform noise, and Reactant's is several times
larger. Being deterministic for a slowly varying zonal state it acts as a persistent zonal-mean forcing every step,
whose integrated effect is the drift of the zonal mean; the m > 0 noise is the same on all backends and grows with
the flow instead.

Why only m = 0: the zonal-mean Fourier coefficient of a ring is the ring sum, up to 784 terms of equal sign; a
matrix product accumulates it sequentially in Float32 (cuBLAS k-loop), an FFT in pairwise butterflies. The m > 0
coefficients of a smooth zonal field nearly cancel and their error is at the level of the terms on every backend.
Confirmed with a CPU emulation (`fourier_m0_emulation.jl`): for the rings of the lowest-layer temperature, the
weighted ring sums (about 10.75) have an error of rms 7.0e-7 with FFTW's `rfft`, **2.6e-5 with a sequential Float32
sum of the east-west pairs times the weight** (what the matrix product does, 37x FFTW) and 5.3e-7 with a pairwise
Float32 sum. Propagated through a Float64 Legendre transform these ring-sum errors imply a zonal-mean spectral error
of 3.3-3.9e-6 per band for FFTW (measured on the CPU: 3.6-4.7e-6) and **1.15-1.20e-4 for the sequential sum
(measured on Reactant: 1.1-1.3e-4)**, flat over the degrees as measured. The mechanism is therefore established:
the cause of the zonal-mean difference is the Float32 accumulation order of the ring sums in Reactant's Fourier
transform as a matrix product.

Fix candidates, emulated in the same script: (a) subtract the mean of the pairs of every ring, computed with a tree
reduction (XLA's `reduce` on the GPU), before the matrix product and add it back to the m = 0 coefficient, so that
the sequential sum only accumulates small residuals; (b) Float64 accumulation of the Float32 products (a Float64
`dot_general` for the Fourier stage; on an H100 FP64 tensor-core products run at the speed of the FP32 products
the transform uses with `full_precision = true`, on consumer GPUs 32x slower). Both bring the implied zonal-mean
error back to the FFT's level: ring-sum error rms 3.5e-7 (a) and 2.2e-7 (b) against 2.6e-5 as is and 7.0e-7 for
FFTW; implied zonal-mean spectral error 1.5-2.0e-6 (a) and 0.9-1.1e-6 (b) per band against 1.2e-4 as is and
3.3-3.9e-6 for FFTW. (a) changes only the
forward Fourier transform of `SpeedyTransformsReactantExt.jl` (`bands_fourier_forward`, `dft_fourier_forward`) and
costs one reduction and one subtraction per ring; it also applies to the inverse direction, where the m = 0
coefficient times the (exactly 1) cosines is only one product per point, so no fix is needed there.

### Fix candidate (a) implemented as an override and measured

`step_experiment/fourier_fix_reactant.jl` overrides `bands_fourier_forward` of the Reactant extension (included
after the packages, the repository untouched): the mean of the east-west pair sums of every ring is computed with a
fused Float64 reduction over the ring's own pairs, subtracted before the matrix product and added back to the m = 0
coefficient as `Float32(mean × Σ_p W[0, p])` with the row sum also in Float64. A first version with the mean reduced
in Float32 only halved the error at high degrees: XLA's reduction of 392 values of about 580 is the limiting rounding
then. With the Float64 mean (`transform_m0_noise.jl --fix`):

| field | m=0 error l 0-31 / 32-127 / 128-191 / 192-256: CPU | Reactant as is | **Reactant with fix** | m>0: CPU / as is / fix |
|---|---|---|---|---|
| temperature | 3.7e-5 / 4.6e-6 / 3.6e-6 / 4.7e-6 | 1.3e-4 / 1.2e-4 / 1.2e-4 / 1.1e-4 | **3.7e-5 / 4.1e-6 / 2.3e-6 / 2.3e-6** | 2.4e-7 / 2.8e-7 / **6.6e-8** |
| u | 7.5e-7 / 1.0e-7 / 7.8e-8 / 9.7e-8 | 1.5e-6 / 1.2e-6 / 1.9e-6 / 1.1e-6 | **7.5e-7 / 7.3e-8 / 6.3e-8 / 6.2e-8** | 4.7e-9 / 5.6e-9 / **1.3e-9** |
| vorticity | 1.6e-6 / 2.5e-7 / 2.5e-7 / 2.2e-7 | 4.1e-6 / 3.0e-6 / 4.5e-6 / 4.2e-6 | **1.2e-6 / 1.8e-7 / 1.4e-7 / 1.4e-7** | 1.2e-8 / 1.3e-8 / **3.5e-9** |

With the fix Reactant's zonal-mean error is at or below the CPU's in every band, and its m > 0 error is 4x below
the CPU's (the residuals of a nearly zonal ring are small, so the whole product rounds less). The reduction and the
subtraction are elementwise, memory-bound work on an array the transform materialises anyway.

Model level (`step_experiment.jl reactant-gpu --fix --name reactant-gpu-fix`, the one-day JW run of the step-level
experiment with the override, `step_analysis.jl cpu <variant> 1,289`): difference to the CPU of the spectral
prognostic variables in the lowest layer, zonal-mean (m = 0) and eddy (m > 0) parts, each relative to the rms of the
CPU's coefficients of the same part, after the first step and after one day (step 289):

| variable, lowest layer | step | m=0: Reactant as is | CUDA | **Reactant with fix** | m>0: as is | CUDA | **fix** |
|---|---|---|---|---|---|---|---|
| vorticity | 1 | 1.5e-6 | 3.5e-7 | **2.5e-7** | 9.5e-6 | 8.0e-6 | **9.1e-6** |
| vorticity | 289 | 1.3e-2 | 9.1e-4 | **6.7e-4** | 2.8e-2 | 1.6e-2 | **1.7e-2** |
| divergence | 1 | 4.2 | 5.0e-1 | **4.4e-1** | 2.6e-3 | 3.3e-3 | **2.4e-3** |
| divergence | 289 | 2.0 | 1.1e-1 | **7.1e-2** | 1.8e-1 | 8.1e-2 | **7.2e-2** |
| temperature | 1 | 1.8e-6 | 1.8e-7 | **1.7e-7** | 3.5e-2 | 3.1e-2 | **2.2e-2** |
| temperature | 289 | 1.7e-6 | 1.7e-7 | **1.8e-7** | 3.3e-3 | 1.8e-3 | **2.9e-3** |
| surface pressure | 289 | 1.3e-7 | 3.4e-8 | **2.6e-8** | 5.2e-3 | 3.0e-3 | **4.6e-3** |

(The zonal-mean divergence of the JW state is nearly zero, hence the large relative numbers in that row.) With the
fix the zonal-mean difference of Reactant is at or below CUDA's in every variable, after the first step and after
one day: the absolute zonal-mean vorticity difference after one day drops from 4.4e-2 to 2.2e-3 (CUDA 3.0e-3), its
share of the total difference from 100 % to 62 % (CUDA 78 %), and its spectrum is no longer concentrated at high
degrees. The eddy differences are unchanged within the spread of the backends. The persistent zonal-mean drift of
the verification runs is therefore fully explained by the zonal-mean rounding noise of the truncated DFT.

Performance (required: the transform must not get slower): `transform_timing.jl` times the compiled grid→spectral
and spectral→grid transforms at T256 and T512 with K = 217 fields (the batched transform of a 24-layer model) and
one compiled `time_step!` of the JW T256L24 model, baseline against fix, alone on the login node's A40, median of
20 blocks of 10 calls with `Reactant.synchronize` on the output after every call (a first measurement that waited
with a host read of one element was invalid: the read cost 90 ms per call, the same 95 ms came out at T256 and T512).

| A40, K = 217 fields | baseline | fix, Float64 mean | change |
|---|---|---|---|
| T256 grid→spectral | 6.87 ms | 10.52 ms | **+53 %** |
| T256 spectral→grid | 12.46 ms | 12.45 ms | 0 (unchanged code) |
| T512 grid→spectral | 43.17 ms | 54.52 ms | **+26 %** |
| T512 spectral→grid | 58.43 ms | 58.45 ms | 0 |
| JW T256L24 `time_step!` | 21.6 ms | 24.0 ms | +11 % (the synchronisation does not always cover the whole step: minimum 0.6 ms) |

The minimum and the median agree to 0.1 % for the transforms (a second baseline run reproduced 6.871 and 43.167 ms),
so the slowdown is real and far outside the noise: **the Float64 variant fails the requirement.** Variants of the
same idea (`fourier_fix_reactant.jl`, selected with `FOURIER_FIX`), accuracy from `transform_m0_noise.jl --fix`
(the JW temperature, zonal-mean error rms per degree band against the Float64 reference, and the m > 0 error) and
time from `transform_timing.jl --fix --no-jw` (grid→spectral, K = 217, A40; the inverse is untouched):

| variant | what | m=0 error, l 0-31 / 32-127 / 128-191 / 192-256 | m>0 | T256 | T512 |
|---|---|---|---|---|---|
| CPU (FFTW) | | 3.7e-5 / 4.6e-6 / 3.6e-6 / 4.7e-6 | 2.4e-7 | | |
| Reactant as is | sequential Float32 ring sums | 1.3e-4 / 1.2e-4 / 1.2e-4 / 1.1e-4 | 2.8e-7 | 6.87 ms | 43.17 ms |
| `float64` | Float64 ring mean subtracted, Float64 add-back | 3.7e-5 / 4.1e-6 / 2.3e-6 / 2.3e-6 | 6.6e-8 | 10.52 (+53 %) | 54.52 (+26 %) |
| `float32mean` | Float32 ring mean, add-back in Float64 with the row sum of the matrix | 3.6e-5 / 4.2e-6 / 2.2e-6 / 2.3e-6 | 6.6e-8 | 10.45 (+52 %) | 54.55 (+26 %) |
| `tree_m0` | no subtraction, m = 0 replaced by weight × XLA tree reduction of the ring | 4.6e-5 / 5.5e-6 / 4.4e-6 / 4.6e-6 | 2.8e-7 | 7.30 (+6 %) | 47.08 (+9 %) |
| `shift1` | the ring's first pair sum subtracted (a tiny gather, fuses), add-back in Float64, one concat | 3.7e-5 / 4.5e-6 / 2.0e-6 / 2.2e-6 | 6.6e-8 | 10.05 (+46 %) | 52.71 (+22 %) |
| `aug` | the shift added back by the product: an extra matrix column (row sum) and an extra gathered slot (the shift) | 3.9e-5 / 4.3e-6 / 3.4e-6 / 2.5e-6 | 6.6e-8 | 13.10 (+91 %) | 75.96 (+76 %) |
| **`shift_half`** | half the first pair sum subtracted from both gathered points, `concat(x + y, x - y)` kept, add-back in Float64 | **3.7e-5 / 4.3e-6 / 2.1e-6 / 2.1e-6** | **1e-13** | **7.16 (+4.1 %)** | **43.81 (+1.5 %)** |
| `shift_host` | `shift_half` with the row sums as host constants (17 fused kernels, as the baseline) | same | same | 7.13 (+4.1 %) | 43.73 (+1.4 %) |
| **`shift_one`** | the whole shift subtracted from the first point only, `concat((g1 - s) + g2, g1 - g2)`, host row sums | **same** (bitwise, except vorticity at 1e-10) | **same** | **6.92 (+0.5 %)** | **43.73 (+1.2 %)** |
| `shift_nocorr` | `shift_one` without the add-back (wrong; timing probe) | | | 6.91 | 43.81 |

`shift1` settles where the cost sits: no reduction at all, one gathered value per ring subtracted, and still +46 %.
`aug` is accurate too (the product does add its slot last) but slower still: its contraction length 393 is no longer
a multiple of the GEMM's tile. XLA's optimized HLO (`hlo_dump.jl` with `--xla_dump_to`, `hlo/baseline`,
`hlo/shift1`) shows what `shift1` pays for: in both, each band's operand is formed by one fused kernel (two gathers,
sum and difference, concatenation) and multiplied by the same Triton GEMM fusion, with no additional large array.
But the optimizer rewrote the baseline's `concat(g1 + g2, g1 - g2)` with the shift, `concat(g1 + g2 - s, g1 - g2)`,
into `concat(g1 + g2, g1) - concat(broadcast(s), g2)`: a subtract-rooted loop fusion with two concatenates and a
broadcast inside instead of XLA's concatenate emitter, and that kernel is 3 ms slower. The cost is an optimizer
artefact, not inherent to the shift. Hence one more variant, `shift_half`: half the shift subtracted from both
gathered points before the sum and the difference, `x = g1 - s/2`, `y = g2 - s/2`, `concat(x + y, x - y)`, which keeps
the baseline's pattern (an add and a subtract under the concatenate, which the rewrite does not touch); the
difference `x - y` equals `g1 - g2` up to rounding, exactly where the residuals are small. It works: the optimized
HLO of `shift_half` (`hlo/shift_half`) has the same concatenate-rooted operand fusions as the baseline, the
zonal-mean error is the CPU's, and the m > 0 error all but vanishes (1e-13 instead of 2.8e-7: the products of the
small residuals round far less). The forward transform costs 7.16 instead of 6.87 ms at T256 (+4.1 %) and 43.81
instead of 43.17 ms at T512 (+1.5 %); the inverse is unchanged, so the pair of transforms is +1.5 % and +0.6 %. The
remaining 0.3 ms: the baseline runs 17 fused kernels, `shift_half` 21, the four extra ones the tiny reductions of
the row sums from the (traced) matrix, plus the two gathers of the shift and the extra subtractions inside the big
fusions. `shift_host` takes the row sums as host constants instead (the ring's pairs times its solid angle, from the grid
type: `get_solid_angles(S.grid)` is traced inside the compiled transform, and `eltype(data)` is the traced number
type there, so the plain format has to come from the transform's type parameter). That removes the four kernels
(17 fused kernels, as the baseline) but not the time: 7.13 ms at T256 (+4.1 %, baseline 6.85 in the same session)
and 43.73 at T512 (+1.4 %). The remaining 0.3 ms (T256) / 0.6 ms (T512) are inside the two big fusions: the operand
kernel now reads the broadcast shift and subtracts twice per pair, the final kernel adds the correction. Two probes
(`shift_one`: the whole shift subtracted from the first point only, one subtraction per pair and the differences
bit-identical to the baseline; `shift_nocorr`: the same without the add-back, wrong but a timing probe) settle it:
the add-back costs nothing (`shift_nocorr` = `shift_one`), the second subtraction of the half-shift did. `shift_one`
is within the run-to-run spread of the baseline at T256 (6.92 against 6.85-6.88 ms, +0.5 %) and +0.5 ms at T512
(+1.2 %); its coefficients are bitwise those of `shift_half` for temperature, u and orography and differ by 1e-10
for vorticity (the subtractions are exact for these data). On the H100, however, `shift_one` is the slower form
(next table), so the recommendation below is the half-shift.

Model level with `shift_host` (`results/reactant-gpu-shift_host`, one day, difference to the CPU, lowest layer,
relative to the CPU's rms of the same coefficients): vorticity m = 0 7.0e-4 (as is 1.3e-2, CUDA 9.1e-4, Float64
variant 6.7e-4), m > 0 1.7e-2 (as is 2.8e-2, CUDA 1.6e-2); divergence m = 0 7.2e-2 (as is 2.0, CUDA 1.1e-1);
temperature m = 0 1.8e-7 (as is 1.7e-6, CUDA 1.7e-7); surface pressure m = 0 2.8e-8 (as is 1.3e-7, CUDA 3.4e-8). The
cheap variant removes the zonal-mean drift exactly as the Float64 one did: Reactant's zonal-mean difference is at
or below CUDA's in every variable. The same holds for `shift_one` (`results/reactant-gpu-shift_one`, step 289,
lowest layer): vorticity m = 0 6.3e-4 relative (absolute 2.1e-3 against CUDA's 3.0e-3 and 4.4e-2 as is), m > 0
1.7e-2; divergence m = 0 8.5e-2; temperature m = 0 1.8e-7; surface pressure m = 0 2.8e-8; after the first step the
numbers are those of `shift_host` to three digits. On the H100 (jobs 3835604 and 3866203, `submit_timing_h100.sh`, two runs each, K = 217; the baseline of the second
job was 1.645 / 1.650 ms at T256 and 9.108 / 9.167 ms at T512, the percentages are against the baseline of the same job):

| H100 | baseline | `shift_half` | `shift_host` | `shift_one` |
|---|---|---|---|---|
| T256 grid→spectral | 1.651 / 1.652 ms | 1.712 / 1.709 (+3.6 %) | 1.702 / 1.702 and 1.701 / 1.694 (+3.1 %) | 1.788 / 1.780 (**+8.3 %**) |
| T256 spectral→grid | 1.897 / 1.900 | 1.900 / 1.896 | 1.899 / 1.897 | 1.900 / 1.894 |
| T512 grid→spectral | 9.206 / 9.211 | 9.413 / 9.407 (+2.2 %) | 9.390 / 9.394 and 9.346 / 9.334 (+2.1 %) | 9.299 / 9.286 (+1.7 %) |
| T512 spectral→grid | 14.311 / 14.313 | 14.315 / 14.308 | 14.314 / 14.316 | 14.208 / 14.197 |
| JW T256L24 `time_step!` | 4.01 / 4.00 | 4.05 / 4.05 (+1 %) | 4.04 / 4.04 (+0.9 %) | 4.17 / 4.16 (+4 %) |

(The time step's synchronisation does not always cover the whole step, minimum 0.5 ms, so its median is a rough
figure.) The cheapest form depends on the GPU: on the A40 the single subtraction (`shift_one`) is within noise of
the baseline at T256, on the H100 it is the slowest of the three there (+8 %, and +4 % on the time step), while the
half-shift (`shift_host`) costs +3 % at T256 and +2 % at T512 on the H100 and +0.9 % on the time step. The two forms
differ only in which fused kernel XLA emits for the operand; neither reaches the baseline on the H100. **For the
repository the half-shift form (`shift_host`) is the one to implement**: the same accuracy, and the smaller and more
uniform cost on the paper's GPU (+3 % / +2 % of the forward transform, +1.5 % / +1 % of the pair of transforms,
+0.9 % of a T256L24 time step, within that measurement's noise). What remains between it and the baseline is the
broadcast shift read and the two subtractions inside the operand kernel; a dump of the H100's optimized HLO
(`hlo_dump.jl` in a job) would show why the single-subtraction kernel is slower there, if that last percent matters.
Three things follow. The mean's own precision is irrelevant (`float32mean` has `float64`'s accuracy): any per-ring
shift cancels exactly, only the add-back's row sum has to be accurate, which is what the earlier Float32 attempt got
wrong (its row sum was reduced by XLA in Float32). The cost of the mean variants is not the arithmetic but the
reduction *before* the product: the stacked pairs can only be formed once the ring means exist, so the fused
gather-add-stack kernel splits and the gathered field is materialised and read again. And `tree_m0` restores the
CPU's accuracy (its m > 0 error stays that of the unchanged product) for one extra reduction and one concatenation,
+6-9 %: better, not free. Two more variants are under test:

- `shift1`: subtract the ring's *first* pair sum instead of its mean (a gather of one value per ring and field, so
  the subtraction fuses into the kernel that forms the pairs), add it back in Float64 as shift × row sum, one
  concatenation. For a smooth field the residuals are of the size of the variation along the ring, as with the mean.
- `aug`: the same shift, added back by the matrix product itself: the forward matrix of every band gets one extra
  "pair" column (the row sum at m = 0, zeros elsewhere) and the gathered pairs one extra slot holding the shift
  (a mask keeps the slot unshifted): no reduction, no concatenation, no extra pass; the product contracts 393
  instead of 392 terms. It relies on the slot being accumulated last (the product's k-loop runs in order; the
  accuracy test shows whether it does).

The paper's H100 numbers need a cluster job (`submit_timing_h100.sh`, gpupreempt), to be run with the variant that
passes.

### Stage-by-stage comparison of one time step: the explicit dynamics carry it

`stage_experiment.jl`: both backends start from the CPU's initial state and constants (substituted and checked,
step 0 bitwise identical), and one time step is split into stages compiled separately on Reactant: (1)
`reinitialize!`, `reset_tendencies!`, `dynamics_tendencies!` (explicit tendencies), (2) `implicit_correction!`,
(3) `horizontal_diffusion!`, (4) `update_prognostic!` and `transform!`. On the CPU the split reproduces
`time_step!` bitwise (steps 1-3). Comparison (`compare_jls.jl`, `analysis_stages.txt`), step 1, divergence
tendency, zonal-mean part, difference as a multiple of the CPU's zonal-mean rms:

| after stage | top layer | lowest layer | m=0 share | at l ≥ 128 |
|---|---|---|---|---|
| 1 explicit dynamics | **15.6x** | 1.2x | 99-100 % | 97-99 % |
| 2 implicit correction | 16.9x | 4.5x | 97-99 % | 98-100 % |
| 3 horizontal diffusion | 17.8x | 3.5x | 97-100 % | 96-99 % |

The difference is there after the explicit dynamics, before the implicit correction and the diffusion, which
only reshape it. Inside stage 1 the grid-space explicit tendencies agree to rounding (zonal-mean difference of
the v tendency 5e-8 of its rms, of the temperature tendency 2e-8), the vorticity and temperature tendencies in
spectral space agree to 5e-2 of their tiny zonal-mean part, and the spectral divergence tendency does not: the
difference arises in the grid→spectral transform of the explicit tendencies and the spectral operators applied
to them, consistent with the transform measurement above. The transformed products stored in stage 1 show which term: the spectral kinetic energy (transformed from the
grid for the divergence tendency) differs in its zonal mean by 1.2e-1 in the top layer, where the JW jet makes it
largest (4e-7 of its zonal-mean rms, 57 % of the difference at l ≥ 128, where the CPU's coefficients are tiny), and
by 4.5e-4 in the lowest layer. The divergence tendency contains −∇²(kinetic energy + geopotential), and the Laplacian
multiplies a coefficient of degree l by l(l+1): white zonal-mean noise of 1.2e-1 becomes up to 1.2e-1 × 257 × 258
≈ 8e3 near the truncation, the size of the measured 3.4e3 zonal-mean difference of the top-layer divergence tendency
(0.4 of that in the lowest layer, where the kinetic energy is 600x smaller and the measured difference 13). The uT
and vT products of the temperature advection differ by 1e-6 of their zonal-mean rms and the temperature and
vorticity tendencies, which involve no Laplacian of a transformed product, only in their tiny zonal-mean parts. The
Laplacian of the transformed kinetic energy is thus the amplifier that turns the transform's zonal-mean rounding
noise into a 15x zonal-mean divergence-tendency difference, in the top layer most. (The stage snapshots do not hold
the fused transform buffers; the kinetic energy is stored as its own spectral array.)

### Step-level experiment (done, findings above)

`step_experiment.jl` (scratch, work directory `/p/tmp/maxgelbr/code/claude_verification_2026-12-04/step_experiment/`):
the JW case at T256L24 as in `jw/cases.jl`, the initial state computed on each backend (the merged
`set!` fix; the CPU and Reactant initial states are compared bitwise in the analysis), then
`time_step!` called step by step (on Reactant the compiled single step, as `time_stepping!(simulation,
r_time_step!)` does). After steps 1, 2, 3, 4, 6, 12, 24, 72, 145 (12 h) and 289 (one day: the spin-up step plus 288) the spectral
prognostic variables (current leapfrog step), the spectral tendencies that made the step and the
grid-space tendencies are saved. The analysis compares CPU and Reactant per variable, layer and zonal
order (m = 0 against m > 0), which shows (a) whether the tendencies of the identical initial state
already differ systematically in some term and layer, and (b) whether the state difference jumps at
the leapfrog start or accumulates.


