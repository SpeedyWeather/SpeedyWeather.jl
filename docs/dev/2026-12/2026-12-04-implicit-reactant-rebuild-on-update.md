# Rebuild the implicit operators with Reactant only when they change

> Status: **in progress**. Implemented and verified on the Reactant CPU backend (tests, gradient, memory); no measurable saving on CPU, and on GPU (H100) the time step changes by −6 % to +7 % depending on resolution, without a consistent sign. Open: decision, PR. See "Progress".

Date of initial draft: 2026-12-04

Base revision: a2eeb3da90451026576ec4c440476c9ba8a3eeb1

## Originating prompt

> Work on this problem

(with the handoff [`implicit-reactant.md`](implicit-reactant.md) open, which describes the problem)

## Revision log

- 2026-12-04: approach 2 (`@trace if`) chosen after the prototype; approaches 1 and 3 kept as future work.
- 2026-12-04: signed off. Gradient test to run locally (one job); GPU timing skipped for now (open item).
- 2026-12-04: "we should test whether explicitly tracing it and not recomputing every timestep even saves
  compute": added a measurement on the Reactant CPU backend (see Testing and verification).
- 2026-12-10: GPU timing done (handoff
  [`2026-12-10-handoff-implicit-reactant-gpu-timing.md`](2026-12-10-handoff-implicit-reactant-gpu-timing.md)).
  The per-step predicate read-back the plan assumed doesn't happen: the conditional is a node of the
  CUDA graph of the time step. Known limitations and Future work corrected accordingly.

## Problem description

With Reactant the operators of the semi-implicit scheme of the primitive-equation models (R, L, U, W
and the inverse S⁻¹ for every degree l) are rebuilt and inverted on every time step. On the CPU and
GPU they are rebuilt only when they change: when the time step changes in the leapfrog start
(Δt/2, Δt, 2Δt) or when a non-isothermal reference temperature profile
(`GlobalMeanReferenceTemperature`, `MaximumReferenceTemperature`) is updated on its schedule. With the
default `IsothermalReferenceTemperature` they change only in the first two steps.

The reason is that on Reactant the decision `update = (implicit.Δt[] != Δt) | scheduled` is a
`TracedRNumber{Bool}`, which can't be branched on with a plain `if`. The traced
`reinitialize!(implicit, update::TracedRNumber{Bool}, …)` in `SpeedyWeatherReactantExt` therefore
blends the reference profile with `ifelse.(update, Tₖ, temp_profile)` and calls `initialize!(implicit, …)`
unconditionally.

## Background

See the handoff [`implicit-reactant.md`](implicit-reactant.md) for how the trigger works on all
architectures, the accuracy of the Gauss-Jordan inversion (not a reason to change) and the three
approaches considered. In short:

1. Precompute the S⁻¹ for Δt/2, Δt and 2Δt on the host and select one per step. Covers only the
   isothermal reference.
2. Wrap the rebuild in a traced conditional, `@trace if update … end`.
3. Run the leapfrog start outside the compiled loop. Changes `time_steps!` and the benchmarks, and
   still needs 1 or 2 for scheduled profile updates.

Earlier (`mg/new-reactant`, Oct 2026) `@trace if` was avoided because it traced all captured
variables with numbers tracked, i.e. the whole model. Two things make it viable now:

- `@trace track_numbers = false if …` (ReactantCore 0.1.26 and later) leaves plain numbers (`truncation`,
  `nlayers`, parameters) as they are.
- Only the arrays the rebuild needs are captured (the implicit solver, geometry, geopotential,
  atmosphere, adiabatic conversion, the reference temperature inputs and the scaled time step), not the
  model. Every traced array captured becomes an operand and result of the `if` op.

The shallow-water solver (`implicit_shallow_water.jl`) stores no operators. It computes its scalar
inverse inline per mode, so nothing is rebuilt there. No other component takes a traced decision of
this kind: the implicit solver is the only user of `isscheduled` in the time step and the only
`TracedRNumber{Bool}` method in the extension.

## Prototype

A scratch script redefines the extension's method with `@trace track_numbers = false if update` and
checks:

1. the schedule tests of `test/reactant/test_implicit.jl` (CPU against Reactant);
2. that S⁻¹ is untouched on a step without update and, after a time step change, rebuilt to match
   the CPU's LU inverse;
3. whether the optimized program still contains the conditional (`stablehlo.if`/`case`) and no
   unraised kernel call;
4. the state after 20 time steps at T32L8 (one compiled `time_steps!`) against the current code, and the
   time per step (CPU backend).

Environment: Julia 1.12.7, Reactant 0.2.309, ReactantCore 0.1.28, Enzyme 0.13.220 (a private copy of
`test/reactant/Project.toml`; the checked-out `test/reactant/Manifest.toml` pins Reactant 0.2.299, below
the compat bound 0.2.305).

Results (Apple M3, Reactant CPU backend, T32L8 PrimitiveWet):

1. All three schedule testsets pass (`StepSchedule`, `PeriodicSchedule` every 2 h, never), 4/4 each.
2. 5/5 pass. Without an update S⁻¹ keeps the sentinel values written into it, so the rebuild is
   skipped. After a time step change S⁻¹ is rebuilt and agrees with the CPU's LU inverse to
   rtol 1e-5. The reference profile and the stored Δt equal the CPU's.
3. The optimized module of `reinitialize!` contains a `stablehlo.if`, no `kernel_call`/`jit_call` (the
   Gauss-Jordan kernel is raised inside the branch). In the module of the whole `time_steps!` loop that
   XLA compiles, the rebuild is one `stablehlo.if` with 9 results (the 8×8 operators and S⁻¹), inside
   the `stablehlo.while` of the time loop. The only other conditionals are a chain of 10 nested `if`s
   returning integer constants, which the current code's module contains too (10 `if`s there, 11
   with the prototype).
4. The whole loop, compiled once and called 3 times with 20 steps each:

   | | current code | prototype |
   |---|---|---|
   | compile time | 206 s | 188 s |
   | time per step | 11.39, 11.65, 12.14 ms | 11.79, 11.95, 11.62 ms |
   | peak memory | 3.2 GB | 3.5 GB |

   State after 20 steps from the same initial conditions, max |Δ| / max |x|: S⁻¹ 1.6e-8,
   pressure 3.5e-9, temperature 1.7e-7, humidity 1.1e-5, vorticity 2.1e-5, divergence 2.7e-4. That is
   rounding, amplified most in the divergence (test tolerance after 100 steps: 1e-1, norm-relative).

On the CPU backend the rebuild is not measurable at T32L8: building and inverting 8×8 operators for
32 degrees is little computation. The estimated 0.5 ms per step is a GPU cost (kernel launches of many
small operations), so the benefit has to be measured on a GPU.

## Summary of changes

- `src/time_stepping/implicit/implicit_primitive_equations.jl`: move the body of
  `reinitialize!(implicit, update::Bool, …)` after the `update` check into one function that sets the
  reference profile and calls `initialize!(implicit, …)`, taking only the arrays and components it
  needs (no `model`, no `vars`). The CPU/GPU path calls it as before when `update`.
- `ext/SpeedyWeatherReactantExt.jl`: the traced `reinitialize!` computes its inputs (scaled time step,
  global-mean profile, grid temperature) and calls that function inside
  `@trace track_numbers = false if update … end`. The `ifelse` blend and the TODO about the 0.5 ms per
  step go away. The Gauss-Jordan inversion stays (needed inside the trace, accurate enough, see the
  handoff).
- `CHANGELOG.md`: one line. SpeedyWeather is already at `0.26.0-DEV`, so no version bump.

As implemented: `reinitialize!(implicit, update::Bool, Δt, model, vars)` calls
`rebuild_operators!(implicit, operator_inputs(implicit, Δt, model, vars)...)` if `update`.
`operator_inputs` returns the scaled time step, the global-mean temperature profile, the grid
temperature and the four model components. `rebuild_operators!` sets the reference profile and calls
`initialize!`. The extension method calls `operator_inputs` and, inside
`@trace track_numbers = false if update`, `rebuild_operators!`.

## Testing and verification

- `test/reactant/test_implicit.jl`: a new testset that compiles `reinitialize!` and checks that S⁻¹ is
  left as is without an update and rebuilt (matching the CPU) after a time step change. The existing
  schedule testsets stay.
- Locally (one job at a time, T32L8): `test_implicit.jl`, a 20-step comparison with the current code,
  and the PrimitiveWet part of `test_correctness.jl`.
- Differentiation: `test_differentiability_time_steps(PrimitiveWetModel; …)` in `differentation.jl`
  differentiates 6 time steps from the initial state, so both branches (steps 0–2 update, later steps
  don't) are taken. Locally that is a 2–4 GB compile of several minutes; otherwise CI runs it in the
  Reactant `unit` job.
- Compute saved, Reactant CPU backend, both versions compiled in one process (a flag read at trace time
  selects the previous code or the conditional):
  1. isolated: a traced loop of `reinitialize!` and clock steps past the leapfrog start, so the
     previous code rebuilds every iteration and the conditional never does;
  2. the whole time step: both compiled time loops with alternating timed calls, T32L8 and T64L8.
- GPU timing (done 2026-12-10, see Progress): time per step before and after at a few resolutions on one GPU,
  e.g. `benchmark/manual_benchmarking.jl reactant-nvidia-gpu --debug` on both revisions. On GPU the
  balance can differ from the CPU backend: the rebuild costs kernel launches, the conditional a
  predicate read-back per step (it turned out not to need one).

## Progress

Done:

- Prototype (results above). Signed off by the user.
- Implemented in `src/time_stepping/implicit/implicit_primitive_equations.jl`,
  `ext/SpeedyWeatherReactantExt.jl` and `test/reactant/test_implicit.jl`, committed by the user as
  2a316cf83 ("implicit reactant") on branch `mg/implicit-reactant`. Not yet committed: the CHANGELOG line
  and this progress section. Runic finds nothing to change in the code files.
- `test_implicit.jl` with the new testset (isothermal reference) passed on the implementation: 3 schedule
  testsets 4/4 each, new testset 2/2 (7 min, 2.4 GB peak).

- Changed after that run: the new testset now uses `MaximumReferenceTemperature` (its `maximum` over
  the grid temperature is inside the conditional too, untested on Reactant before). It also compares the
  reference profile with the CPU. `implicit_test_simulation` got a keyword `ReferenceTemperature`.
- 2026-12-10: `test_implicit.jl` with that version passed: schedule testsets 4/4 each, new testset 3/3
  (7 min, 2.4 GB peak). Logs in `implicit-reactant-scripts/logs/`.

- 2026-12-10: the PrimitiveWet loop gradient passed, 5/5: the loss, and a finite, non-zero gradient
  through 6 steps for both checkpointing options (`(;)` and `Reactant.Binomial(2)`). Both branches of
  the conditional are taken. 16 min, 3.0 GB resident.
- 2026-12-10: `test_time_loop_memory.jl` (from main, before the merge): PrimitiveDry passes 2/2.
  PrimitiveWet fails, because its loop has a `tensor<37x…>`, an array with one entry per time step.
  That is the vegetation leak fixed in #1464, which was not on this branch yet. To be repeated after
  the merge.
- 2026-12-10: merged `origin/main` (8c97eef35) into the branch, without conflicts apart from the
  CHANGELOG line.

- 2026-12-10, after the merge: `test_time_loop_memory.jl` passes for PrimitiveDry and PrimitiveWet, 2/2
  each. The conditional adds no array with one entry per time step. Runic finds nothing to change in
  `test_implicit.jl`.
- 2026-12-10: does the conditional save compute? Reactant CPU backend (Apple M3), PrimitiveWet, both
  versions compiled in one process (`benchmark_rebuild.jl`). Median of 5 calls, range in brackets:

  | | rebuild every step (previous code) | rebuild only on update (this PR) |
  |---|---|---|
  | `reinitialize!` alone, T32L8 | 11.5 μs per step | 0.2 μs per step |
  | `reinitialize!` alone, T64L8 | 14.9 μs per step | 0.2 μs per step |
  | time step, T32L8 (5 × 100 steps) | 11.07 ms (10.96–11.42) | 11.15 ms (11.13–11.70) |
  | time step, T64L8 (5 × 50 steps) | 38.01 ms (37.40–39.10) | 38.52 ms (37.75–40.05) |

  On the CPU backend the rebuild costs 11–15 μs per step, 0.04–0.1 % of a time step, so the time per
  step shows no saving. The differences of the whole step (+0.7 % and +1.3 % for this PR) are within
  the spread of the calls. The previous code always ran first in each round, so an order effect isn't
  ruled out. If it is systematic, a plausible cause is that the operators are passed through the
  conditional as operands and results, and XLA may copy them every step. The 0.5 ms per step estimated
  in the old TODO comment can only come from a GPU, where each small operation of the rebuild is a
  kernel launch. Only a GPU measurement can show whether this change saves time there. On GPU the
  conditional itself also costs one predicate read-back per step.

- 2026-12-10: GPU timing, handoff
  [`2026-12-10-handoff-implicit-reactant-gpu-timing.md`](2026-12-10-handoff-implicit-reactant-gpu-timing.md).
  NVIDIA H100 80GB HBM3 (driver 580.126.09), Julia 1.12.2, Reactant 0.2.313 (ReactantCore 0.1.28,
  Reactant_jll 0.0.452), CUDA.jl 6.4.1. `benchmark_rebuild.jl gpu <truncation> <nlayers> <steps per call> 10`
  from a worktree at eb413623b, one job and GPU per resolution. Median of 10 calls, range in brackets; which
  version goes first alternates between rounds. The isolated `reinitialize!` includes a clock step.

  | | `reinitialize!` alone, every step | `reinitialize!` alone, on update | time step, every step (previous code) | time step, on update (this PR) | on update / every step |
  |---|---|---|---|---|---|
  | T32L8 (500 steps per call) | 15.5 μs | 26.0 μs | 0.236 ms (0.236–0.243) | 0.240 ms (0.240–0.241) | 1.017 (+4 μs) |
  | T32L16 (500) | 24.0 μs | 23.5 μs | 0.594 ms (0.594–0.604) | 0.558 ms (0.558–0.558) | 0.940 (−36 μs) |
  | T64L8 (500) | 17.1 μs | 24.0 μs | 0.375 ms (0.375–0.380) | 0.400 ms (0.400–0.400) | 1.067 (+25 μs) |
  | T128L8 (200) | 16.5 μs | 23.2 μs | 0.701 ms (0.700–0.716) | 0.704 ms (0.703–0.706) | 1.004 (+3 μs) |
  | T128L16 (200) | 28.8 μs | 27.1 μs | 1.093 ms (1.092–1.119) | 1.127 ms (1.126–1.127) | 1.031 (+34 μs) |
  | T256L24 (100) | 49.6 μs | 24.5 μs | 6.622 ms (6.620–6.713) | 6.520 ms (6.518–6.524) | 0.985 (−102 μs) |

  - The rebuild is cheap on GPU too: 15–50 μs per step, not the 0.5 ms the old TODO comment estimated.
  - The conditional reads nothing back to the host. XLA runs the whole loop body of `time_steps!` as one
    command buffer (CUDA graph) per time step, and the `if` as a conditional node inside it (thunk
    sequence of the HLO dump: `kConditional` inside `kCommandBuffer`). `nsys` at T64L8, one call of 20
    steps: both versions make the same API calls, 22 graph launches, one device-to-host copy (the step
    counter read after the call) and one synchronization. The graphs follow each other with 2.5 μs gaps
    in both. So the premise of the handoff, one predicate copy and synchronization per step, doesn't hold.
  - The difference is GPU time inside the graph: at T64L8 a step's graph runs 340 μs (previous code) and
    363 μs (this PR). The whole step has no consistent sign, from −6 % to +7 %, at every resolution
    beyond the spread of the calls; geometric mean 1.006. Except at T256L24 the difference is larger than
    what the rebuild or the conditional costs in isolation. Reproduced by the unprofiled calls of the nsys
    and HLO dump jobs, each version in its own process: T64L8 +17 to +20 μs per step (3 pairs), T32L16
    −34 μs (1 pair).
  - A plausible cause, from the HLO dumps: the conditional is a fusion barrier. In the previous code XLA
    fuses the rebuild with the work around it. With the conditional, that work splits into more kernels,
    and the rebuild's 8–9 kernels are skipped. Kernels per step outside the branches: T64L8 78 in both
    versions (the previous code's include the rebuild), plus the conditional node and a copy in this PR;
    T32L16 99 against 94. That matches the sign at both resolutions but is not proven: per-kernel times of
    this PR's graph can't be measured, because `nsys --cuda-graph-trace=node` ends in an illegal memory
    access with the conditional node (graph-level tracing works, and the program runs fine without nsys).

  Cross-check with the benchmark suite, `manual_benchmarking.jl reactant-nvidia-gpu --debug` on main
  (8c97eef35) and on this branch, each in its own worktree and process on a different H100, same versions:

  | SYPD | T32L8 | T43L8 | T64L8 | T86L8 | T128L8 | T32L16 | T128L16 |
  |---|---|---|---|---|---|---|---|
  | main | 31038 | 18042 | 9403 | 6020 | 2171 | 11725 | 1385 |
  | this branch | 31646 | 17564 | 8828 | 5984 | 2199 | 12634 | 1358 |
  | branch / main | 1.020 | 0.974 | 0.939 | 0.994 | 1.013 | 1.078 | 0.981 |

  Same sign as the paired measurement for the large differences (T64L8, T32L16, T128L16). At T32L8 and
  T128L8 the suite shows up to ±2 % the other way, within the variation between GPUs and processes.

  Scripts, logs, HLO dumps and nsys reports are outside the repository, in
  `/p/tmp/maxgelbr/code/claude_implicit_gpu_2026-12-10/`: `job_rebuild.sh` (this table), `job_suite.sh`
  (cross-check), `profile_rebuild.jl` with `job_profile.sh`/`job_profile2.sh` (nsys) and `job_dump.sh`
  (`XLA_FLAGS=--xla_dump_to`), output in `logs/` and `dump-*/`. Its `env/` is the benchmark environment
  with Reactant updated to 0.2.313 (the checked-out `benchmark/Manifest.toml` pins 0.2.308).

Open:

1. Decide whether to keep the conditional, given no consistent saving on the CPU backend or on GPU
   (see Recommendation).
2. Commit (with the CHANGELOG line), open the PR, and put its number into the CHANGELOG line (`#NNN`).
3. ~~GPU timing~~: done 2026-12-10, see above.

Recommendation: keep the conditional. It gives Reactant the same rebuild semantics as the CPU and GPU
code, so S⁻¹ comes from the same reference profile as there and is not recomputed, and it removes a
TODO. It is differentiable and adds no memory per step. It costs nothing measurable on the CPU backend.
Don't claim a speed-up in the PR until a GPU timing shows one. If the GPU timing shows that the
predicate read-back costs more than the rebuild, precompute S⁻¹ for Δt/2, Δt and 2Δt instead
(Future work).

GPU timing (2026-12-10): there is no predicate read-back. The time step changes by −6 % to +7 %
depending on resolution (geometric mean +0.6 %), so the PR can't claim a speed-up, and it isn't a
consistent slowdown either. Precomputing S⁻¹ (approach 1) would remove the conditional and its fusion
barrier, but it changes the graph too, so its effect would have to be measured the same way. The
decision is open (item 1).

Scripts and environment, in [`implicit-reactant-scripts/`](implicit-reactant-scripts/) (untracked, not
meant to be committed):

- `reactant_env/`: a copy of `test/reactant/Project.toml` resolved offline to Reactant 0.2.309,
  ReactantCore 0.1.28, Enzyme 0.13.220, Julia 1.12.7. The checked-out `test/reactant/Manifest.toml` pins
  Reactant 0.2.299, below the compat bound 0.2.305, so it is not used.
- `run_reactant_tests.jl`: runs single files of `test/reactant` with the preamble of its `runtests.jl`
  (`using CUDA`, tolerances, `setup.jl`). Pass `- '<code>'` to run code instead of a file.
- `benchmark_rebuild.jl`: the compute-saving measurement, arguments
  `<backend> <truncation> <nlayers> <steps per call> [rounds]`.
- `prototype_trace_if.jl`: the prototype (superseded by the implementation).

Commands, from the repository root (no `--check-bounds=yes`: it breaks raising the kernels):

```bash
S=docs/dev/2026-12/implicit-reactant-scripts
J="env JULIA_NUM_PRECOMPILE_TASKS=1 julia +1.12 --startup-file=no --project=$S/reactant_env"
$J $S/run_reactant_tests.jl test_implicit.jl
$J $S/run_reactant_tests.jl - 'const DIFFERENTIATION_FUNCTIONS_ONLY = true' differentation.jl - \
    'test_differentiability_time_steps(PrimitiveWetModel; compare_with_enzyme = false, options = ((;), (; checkpointing = Reactant.Binomial(2))))'
$J $S/benchmark_rebuild.jl cpu 32 8 100
$J $S/benchmark_rebuild.jl cpu 64 8 50
```

Each is one process; the Reactant compiles peak at about 2.5–3.5 GB.

## Documentation changes

None beyond comments in the code; the docs don't describe the Reactant rebuild.

## Known limitations

- On GPU (H100, Reactant 0.2.313) the conditional is a node of the CUDA graph of the time step and reads
  nothing back to the host, but it seems to act as a fusion barrier: depending on resolution the time step
  is up to 7 % slower or 6 % faster than with the rebuild on every step (see Progress).
- The extension still decides `update` from the traced clock every step (a few scalar operations).

## Future work

- If the resolutions where the conditional is slower matter: precompute S⁻¹ for Δt/2, Δt and 2Δt
  (approach 1 of the handoff) for the isothermal reference, select it by the step counter without a
  conditional, and keep the conditional only for scheduled profile updates. Time it with
  `benchmark_rebuild.jl` as in Progress; it changes the graph too.
