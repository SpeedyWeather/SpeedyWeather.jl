# Zonal-mean difference of Reactant GPU to the CPU in the Jablonowski-Williamson test

> Status: **in progress**. Structure of the difference quantified from the existing runs; leading hypothesis: a rounding-level, zonally symmetric difference in the grid orography (computed by each backend's own kernel, never copied) as a persistent lower-boundary forcing. Tests running: orography perturbed per ring on the CPU, step-level CPU vs Reactant comparison, dumps of the orography on both backends.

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
3. **A fixed, zonally symmetric difference in the lower boundary: the orography.** The dynamics use the
   grid orography directly, `geopotential[ij, nlayers] = gravity * orography[ij] + ...`
   (`dynamics/geopotential.jl`), and the `ZonalRidge` orography is computed once at `initialize!` by a
   kernel with `sin`, `cos` and integer powers of the latitude (`dynamics/orography.jl`), on Reactant as a
   kernel raised to StableHLO with XLA's own Float32 transcendentals. The orography is part of the
   model, not of the variables, so it was *not* copied from the CPU in the runs analysed (only the
   prognostic state was). A rounding-level difference of the orography per ring is exactly a static,
   zonally symmetric, ring-scale perturbation of the lower boundary condition. Order of magnitude: the
   lowest-layer geopotential is dominated by g·orography (about 1e3 m²/s²), whose Float32 ulp is about
   1e-4 m²/s²; a persistent error of that size in the pressure-gradient force of the divergence equation
   at degree 64 (∇² ≈ 1e-10 m⁻²) gives a divergence tendency of 1e-14 s⁻², i.e. a divergent circulation of
   a few 1e-12 s⁻¹ per step that the gravity-wave adjustment turns into a balanced lowest-layer anomaly;
   over a day a few 1e-4 K in temperature (through the vertical advection of the surface lapse rate across
   the thin lowest layer) and, in thermal-wind balance at the 3° scale, 1e-3 m/s and 1e-8 s⁻¹ in vorticity,
   the observed size. This mechanism is persistent (hence flat after the adjustment), zonal (the ridge is),
   lowest-layer, and gives the same signature at T64L8. CUDA computes the same kernel with CUDA.jl's
   libdevice `sin`/`cos`, which may agree with the CPU's to the bit more often than XLA's. **Being
   tested** (below).
4. **Zonally symmetric per-step error in a vertical operation** (vertical integration Σ_k Δσ_k D_k and
   its partial sums for σ̇, vertical advection across the thin lowest layer, geopotential integration),
   as reordered by XLA. Would also act as a steady forcing; the step-level experiment separates it from 3
   (the tendencies of the identical initial state would differ systematically in some layer).
5. **Implicit correction operator built in traced Float32 and inverted without pivoting**: ruled out
   as inaccurate in the verification write-up (2-3e-7 relative, as LU), but a *fixed* per-degree
   difference of 3e-7 in S⁻¹ is a systematic operator difference applied every step. Open (the step
   experiment measures the tendencies after the implicit correction).

## Tests

### Orography perturbed per ring on the CPU (hypothesis 3, running)

`orography_perturbation_run.jl` (work directory `orography_perturbation/`): the CPU run of the
verification with only the grid orography perturbed after `initialize!(model)`, every latitude ring
multiplied by `1 + 1e-7 ξ_j` (ξ standard normal, seed 1; rms 1.7 ulp of Float32), 2 days, results as
`cpu_orography_seed1` next to links to the CPU reference. If this run shows the Reactant signature (zonal-mean
lowest-layer vorticity difference of order 1e-8 in the tropics at day 1, flat to day 2, eddy part at the
noise floor), the mechanism is confirmed; the actual Reactant-vs-CPU orography difference
(`dump_model_arrays.jl`, dumps of the orography, geometry and transform constants on both backends) then
shows whether it is of that size, and a CPU run with Reactant's orography substituted can reproduce the
difference quantitatively.

### Step-level experiment (running)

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

Results: pending.
