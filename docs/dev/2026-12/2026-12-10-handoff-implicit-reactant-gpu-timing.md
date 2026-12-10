# Handoff: does rebuilding the implicit operators only on update save time on GPU? (2026-12-10)

## Goal

Measure, on one NVIDIA GPU with Reactant, whether the change on branch `mg/implicit-reactant` makes the
time step faster. The change makes Reactant rebuild the semi-implicit operators of the primitive
equation models only when they change, inside a traced conditional. The previous code rebuilt them
on every time step. Write the results into the plan,
[`2026-12-04-implicit-reactant-rebuild-on-update.md`](2026-12-04-implicit-reactant-rebuild-on-update.md),
section "Progress".

## Context

- **The change.** The traced `reinitialize!` in `SpeedyWeather/ext/SpeedyWeatherReactantExt.jl` wraps
  `rebuild_operators!` in `@trace track_numbers = false if update`. `update` is true only during the
  leapfrog start (Δt/2, Δt, 2Δt) and when a non-isothermal reference temperature is updated on its
  schedule. With the default isothermal reference it is false after the first three steps.
- **Already verified** on the Reactant CPU backend: the tests, the PrimitiveWet loop gradient, the
  time-loop memory test, and results equal to the previous code to rounding. See the plan.
- **CPU result: no measurable saving.** On the Reactant CPU backend (Apple M3) the rebuild costs
  11.5 μs per step at T32L8 and 14.9 μs at T64L8, the conditional 0.2 μs. That is 0.1 % of a time step or
  less. The whole time step was 11.07 ms against 11.15 ms (T32L8) and 38.01 ms against 38.52 ms (T64L8),
  previous code against new. The differences are within the spread of the calls.
- **Why the GPU could differ.** The old code comment estimated the rebuild at 0.5 ms per step. On GPU
  the rebuild is many small operations, broadcasts on nlayers × nlayers matrices and a Gauss-Jordan
  inversion for every degree. Each can become a kernel launch, so the rebuild can cost much more than
  its arithmetic. On the other hand, XLA on GPU reads the predicate of a conditional back to the host on
  every execution, so the new code adds one small device-to-host copy and a synchronization per step.
  Which of the two costs more is the question.

## How to measure

The script is [`implicit-reactant-scripts/benchmark_rebuild.jl`](implicit-reactant-scripts/benchmark_rebuild.jl).
It compiles both versions in one process: a flag read at trace time selects the previous code or the
conditional. It measures two things:

1. **`reinitialize!` alone:** a compiled loop of 1000 calls of `reinitialize!` plus clock steps, past
   the leapfrog start. The previous code rebuilds in every iteration and the new code never does. This
   gives the cost per step of the rebuild and of the conditional directly.
2. **The whole time step:** both compiled `time_steps!` loops, timed in alternating calls, with the order
   of the two versions alternating between rounds.

Setup, from the repository root on branch `mg/implicit-reactant` (pushed, at least `9b0371e7a`). The
benchmark environment has SpeedyWeather (from the checkout), Reactant, CUDA, Statistics and Printf.
Reactant must be at least 0.2.305 (compat bound); check `Pkg.status("Reactant")`, as a stale
`Manifest.toml` can pin an older one.

```bash
julia --project=SpeedyWeather/benchmark -e 'using Pkg; Pkg.instantiate(); Pkg.status(["Reactant", "CUDA"])'
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv
```

Runs, with arguments `<backend> <truncation> <nlayers> <steps per call> <rounds>`. Each run compiles two
time loops and four small programs, a few minutes per resolution. Don't use `--check-bounds=yes`: it
breaks raising the kernels.

```bash
S=docs/dev/2026-12/implicit-reactant-scripts
julia --project=SpeedyWeather/benchmark $S/benchmark_rebuild.jl gpu 32 8 500 10
julia --project=SpeedyWeather/benchmark $S/benchmark_rebuild.jl gpu 64 8 500 10
julia --project=SpeedyWeather/benchmark $S/benchmark_rebuild.jl gpu 128 8 200 10
julia --project=SpeedyWeather/benchmark $S/benchmark_rebuild.jl gpu 128 16 200 10
```

If time permits, also `gpu 256 24 100 10`. Choose the steps per call so that one call takes at least
about 0.5 s. Check the first output line: it lists the devices Reactant uses, which must be the GPU.

Optional cross-check with the benchmark suite: `manual_benchmarking.jl reactant-nvidia-gpu --debug`
on this branch and on `origin/main` (the branch is main as of 8c97eef35 plus this change). Compare the
SYPD of the PrimitiveWet sweep. Don't commit the README/JSON that the suite rewrites.

## What to report

Per resolution, the lines the script prints: the two `isolated reinitialize!` lines (μs per step), the
two time-step lines (median ms per step with min and max), and the ratio "on update / every step".
Also the GPU model, the Julia, Reactant and CUDA versions, and the date. Put them as a table into the
plan's Progress section.

## How to read the result

- **New code faster, beyond the spread:** keep the change. The PR may then say that it saves time on
  GPU, by the measured amount.
- **No difference:** keep it for its semantics (Reactant rebuilds when CPU and GPU do), but claim no
  speed-up. That is the plan's current recommendation.
- **New code slower:** then the conditional costs more than the rebuild. The isolated lines show
  this directly (on update > every step). A profile (`nsys profile`) would show the predicate copy as a
  small device-to-host memcpy per step. The alternative is approach 1 of the original handoff
  [`implicit-reactant.md`](implicit-reactant.md): precompute S⁻¹ for Δt/2, Δt and 2Δt on the host and
  select one per step by the step counter with an index in the correction kernel, without a conditional.
  That covers the default isothermal reference; scheduled reference updates would still need the
  conditional. Report the numbers before changing anything.
