# Reactant GPU performance of `BulkRichardsonDiffusion`

> Status: **in progress**. Phase 0 (reproduce and attribute the slowdown at T256L8 on the H100) is next; so far
> only the debug benchmark of the regression check exists.

Date of initial draft: 2026-11-27

Base revision: `dacce5931` (`origin/mg/investigate-reactant-warning` = `origin/main` `a531cdf32` + `fb8723467`
"vertical diffusion without runtime loops" + changelog). This document is drafted in the main checkout
(`mg/bulk-richardson-reimplemented`, untracked) and goes to the branch with the fix.

## Originating prompt

> make a very quick regression check of Reactant GPU of `main` against the last released version

> the current state should be mg/investigate-reactant-warning, not main

> Okay we need to find the proper reason for this and improve the performance. Our inital experiments in the
> BulkRichardonDiffusion implementation (see plan) showed very good GPU performacne for the scheme. In your analysis
> please target T256L8 for now, as this is a good compromise between performance nad high-res. Final confirmations
> should be done with T512L24 as well though

> also make a new plan for this investigation and keep track of it

## Revision log

- 2026-11-27: initial draft, after the regression check of the branch against v0.25.0.
- 2026-11-27, user: "a suspicion i have it that the rewrite to the column range form caused problem. continue your
  current investigation but add this as a thing to check in case you are out of ideas" → hypothesis H6.
- 2026-11-27, user: "in your tests you don't have to use very long rollouts, our benchmarks also don't use long
  rollouts" → timing runs from now on with about 50–100 steps × 3 timed runs (the running phase 0 job uses 200 × 5,
  a few seconds of GPU time against minutes of compilation, so it was not restarted).

## Problem description

Debug benchmark (`manual_benchmarking.jl reactant-nvidia-gpu --debug --length 2`, PrimitiveWet, Float32) on an H100,
Reactant 0.2.308 for both, harness of `origin/main` for both, one run each (job 3618632 for v0.25.0, 3623898 for
the branch; `$R/results/report_branch.md`, `$R = /p/tmp/maxgelbr/code/Speedy2/claude_regression_reactant_2026-11-27`).
Time per step = Δt / (SYPD · 365.25).

| T | L | Δt [s] | v0.25.0 SYPD | branch SYPD | change | v0.25.0 [ms/step] | branch [ms/step] | added [ms/step] |
|---|---|---|---|---|---|---|---|---|
| 32 | 8 | 2400 | 24287 | 33718 | +39 % | 0.271 | 0.195 | −0.08 |
| 43 | 8 | 1786 | 17828 | 9759 | −45 % | 0.274 | 0.501 | +0.23 |
| 64 | 8 | 1200 | 9593 | 5832 | −39 % | 0.342 | 0.563 | +0.22 |
| 86 | 8 | 893 | 5483 | 3712 | −32 % | 0.446 | 0.659 | +0.21 |
| 128 | 8 | 600 | 2450 | 1469 | −40 % | 0.670 | 1.118 | +0.45 |
| 32 | 16 | 2400 | 12034 | 11820 | −2 % | 0.546 | 0.556 | +0.01 |
| 128 | 16 | 600 | 1328 | 876 | −34 % | 1.237 | 1.875 | +0.64 |

Geometric mean −26 %. Spread of the 5 timed runs per configuration 0–4 %, so this is not noise. The added time is
roughly constant (≈ 0.22 ms) from T43 to T86 at L8 and grows at T128, and T32 got *faster*.

## Background

- **What the bulk Richardson plan measured** (`2026-11-19-bulk-richardson.md`, 8.4, 8.5, 8.17.3): GPU costs with
  **CUDA.jl only**. There the scheme roughly doubles the fused column kernel but costs only 1.4–2.8 % of a time
  step at T256/T512 (e.g. +0.52 ms on an 18.5 ms step at T256L24). For Reactant only the *correctness* of raising
  was checked, on Reactant's CPU backend (8.3, 8.17.4). **Reactant performance on the GPU was never measured.**
- 2026-11-21 Reactant GPU regression check with bisection (`claude_regression_reactant_2026-11-21/`): −31 % to −38 %
  against main and v0.25.0, first bad commit `b7bdfdd1e` "make it default" on the bulk Richardson branch.
- v0.25.0 has no vertical diffusion by default (`vertical_diffusion = nothing`). The scheme became the default with
  #1422 (`cfc468500` on main). Between v0.25.0 and the branch there are 18 other PRs (#1362 diagnostics, #1408
  compilable output, #1431 reevaporation, …), none of them measured on Reactant GPU individually since 2026-11-21.
- Structure of the scheme on the branch: written for a range of columns. On the CPU all columns at once (layers
  outer, columns inner, `@simd`); in the fused column kernel (CUDA, Reactant) one column per thread, passed as
  `SingleColumn(ij)` (`fb8723467`, so that the column loops have a compile-time length of one). The layer loops
  (`1:nlayers`, `(nlayers-1):-1:1`, …) have run-time bounds (`model.geometry.nlayers`, `size(x, 2)`): virtual
  temperature, boundary layer height, the stability correction, the conductances, and per coupled pair of variables
  one forward and one backward sweep, with values of layer k−1 read back from arrays written in the same loop.
  Scratch: two 3D (`a`, `b`) and two 2D arrays.
- Rough scale: if the added 0.45 ms at T128L8 (0.5 M point-layers) is all the scheme, Reactant spends about ten times
  more per point-layer than CUDA.jl did at T256L24 (0.52 ms for 6.3 M).

## Hypotheses

- **H1, loops as XLA while loops.** Layer loops with run-time trip counts are raised to `stablehlo.while`. XLA runs
  a while loop on the GPU from the host: the predicate is copied to the host each iteration, which synchronises and
  breaks command buffers (CUDA graphs). That gives a per-step overhead roughly independent of the grid, as seen from
  T43 to T86. Check: count `while` in the optimised HLO; nsys timeline (device-to-host copies, gaps between
  kernels). Fix candidates: compile-time layer count (unrolled loops), XLA options for while loops.
- **H2, whole-array copies per layer.** Each loop iteration reads and writes layer slices of 3D arrays through
  `dynamic_slice`/`dynamic_update_slice`. If XLA cannot do these in place it copies whole arrays per iteration, a
  cost that grows with grid size × layers (T128, L16). Check: copies in the HLO buffer assignment, memcpy in nsys.
- **H3, lost fusion.** The scheme splits the fused column kernel into many kernels or keeps the other
  parameterizations from fusing, so they get slower too. Check: kernels of the column parameterizations with and
  without the scheme.
- **H4, not the scheme.** Part of the difference comes from other changes since v0.25.0. Check: the branch with
  `vertical_diffusion = nothing` against v0.25.0.
- **H5, T32 faster.** Unexplained; low priority, but may point to a compilation choice (e.g. command buffers) that
  changes with resolution.
- **H6, the range form (user's suspicion).** The rewrite of the scheme into the column-range form (layers outer,
  `@simd ivdep` column loops inside, values of layer k−1 read back from arrays) raises differently from the earlier
  per-column form. Evidence so far against it as the *only* cause: the 2026-11-21 bisect ran on the per-column form
  (the range form was only planned that day) and already found −31 % to −38 % at "make it default" (`b7bdfdd1e`),
  with debug-sweep numbers close to today's. It may still add to the cost. Check if H1–H3 leave it open: the last
  per-column commit of the bulk Richardson branch against the range form, T256L8, Reactant GPU, same harness. On
  `origin/mg/bulk-richardson-reimplemented` the range form is `edb7675f2` ("flip loop order", 2026-11-23); the
  scheme's previous commit is `161719fed` (bounds-check fixes, per column). #1422 was squash-merged, so these
  commits are only on that branch.

## Phases

Workspace outside the repository: `$W = /p/tmp/maxgelbr/code/Speedy2/claude_reactant_vdiff_perf_2026-11-27/`
(scripts, logs, prototype trees). H100 via Slurm on `gpushort` only (user's choice), Reactant 0.2.308 pinned unless
noted, Float32, default `PrimitiveWetModel` from the default initial conditions plus a spin-up.

0. **Reproduce and attribute at T256L8.** ms per step of the compiled time loop (compiled once, several timed runs)
   for v0.25.0 (no scheme), the branch with `vertical_diffusion = nothing`, and the branch as is. The same two branch
   setups with CUDA.jl as the reference for what the scheme should cost. Result: how much of the slowdown is the
   scheme (H4).
1. **Locate.** For the branch with and without the scheme: the optimised HLO (`XLA_FLAGS=--xla_dump_to`): while
   loops, fusions, copies of the time-step body; an nsys (or Reactant `with_profiler`) profile of the timed runs:
   which kernels or gaps make up the added time. Result: H1–H3 confirmed or ruled out.
2. **Prototype fixes** outside the repository, each measured at T256L8 on Reactant GPU and CUDA.jl, and checked for
   correct raising (raised against not raised on the same state, as in 8.17.4 of the bulk Richardson plan).
   Candidates follow from phase 1.
3. **Implement** the chosen fix on `mg/investigate-reactant-warning`, after the user has signed off on the choice.
   Tests: `test/parameterizations/vertical_diffusion.jl`, Reactant correctness CPU against Reactant (dry and wet),
   GPU suite (A40), Enzyme if the CPU path changes.
4. **Confirm**: T256L8 and **T512L24** ms per step before and after on Reactant GPU and CUDA.jl, the debug benchmark
   sweep against v0.25.0 (patched regression script, `$R`), CPU not slower.

Goal: the scheme costs on Reactant GPU about what it costs on CUDA.jl (a few % of a T256L8 time step), and the
debug sweep is within the regression threshold (geometric mean ≥ 0.85) of v0.25.0, ideally within noise.

## Progress protocol

| Phase | State |
|---|---|
| 0 Reproduce and attribute at T256L8 | running: jobs 3639228 (Reactant: branch, branch without the scheme, v0.25.0; HLO dumps) and 3639229 (CUDA.jl reference, nsys profiles of the Reactant timed runs); script `$W/step_time.jl` |
| 1 Locate | – |
| 2 Prototype fixes | – |
| 3 Implement | – |
| 4 Confirm (T256L8, T512L24, debug sweep) | – |

## Known limitations

## Future work
