#=
Long integrations of the PrimitiveWet model at T32L8 (default configuration) on Reactant with an NVIDIA GPU:
100, 200, ..., 1000 simulated years, each period timed NREPEATS times from the same initial state, plus a short
reference run as in the benchmark suite (the T32L8 row of the PrimitiveWet resolution sweep with `--length 2`,
2402 steps ≈ 67 days). As the benchmark suite: no output and no feedback (they would synchronize the device),
the time loop of every period compiled once into one program (`SpeedyWeather.time_steps!`) and only its
execution timed. The final state of every run is checked for NaN/Inf (Reactant runs have no NaN detection).
Results are written to OUTDIR/results.json after every period; the figure (OUTDIR/long_integration.pdf/.png)
is made at the end by plot_long_integration.jl, which can also be run on its own. Standalone, not part of the
benchmark suite (manual_benchmarking.jl). From the repository root, on a machine with an NVIDIA GPU:

    julia --project=SpeedyWeather/benchmark SpeedyWeather/benchmark/long_integration.jl [OUTDIR]

OUTDIR defaults to SpeedyWeather/benchmark/assets/long_integration. Takes about 3 h on an H100.
=#

using CUDA                  # before Reactant and SpeedyWeather: Reactant's kernel raising needs it
using Reactant, SpeedyWeather, Dates, Printf, JSON3, InteractiveUtils

const PERIODS_YEARS = 100:100:1000     # simulated periods, a year is 365 days in SpeedyWeather
const NREPEATS = 3                   # timed runs per period
const TRUNCATION = 32
const NLAYERS = 8
const REFERENCE_TIMESTEPS = 2400    # the benchmark's T32L8 run with `--length 2` (n_timesteps(32, 8, 2))

const OUTDIR = isempty(ARGS) ? joinpath(@__DIR__, "assets", "long_integration") : abspath(ARGS[1])
mkpath(OUTDIR)
const RESULTS_PATH = joinpath(OUTDIR, "results.json")

Reactant.set_default_backend("gpu")
platform = Reactant.XLA.platform_name(Reactant.XLA.default_backend())
platform == "cuda" || error("Reactant's GPU client is `$platform`, not CUDA")

# reading the clock (an output of every compiled time step) from the device waits for the last time step
synchronize_device(simulation) = (Int(simulation.variables.prognostic.clock.time_step_counter); nothing)

# NaN/Inf anywhere in the spectral prognostic variables
function finite_state(simulation)
    (; prognostic) = simulation.variables
    return all((:vorticity, :divergence, :temperature, :humidity, :pressure)) do name
        all(isfinite, on_architecture(SpeedyWeather.CPU(), getproperty(prognostic, name).data))
    end
end

# A simulation of `period` from a copy of the initial conditions `initial_variables`, initialized as in `run!`
# (clock, scaling of vorticity and divergence, transform to grid space). Reactant's `deepcopy` keeps the views
# into the fused arrays of the variables aliased (unlike CUDA's)
function initialized_simulation(initial_variables, model, period)
    simulation = Simulation(deepcopy(initial_variables), model)
    initialize!(simulation; period)
    return simulation
end

# Compile the time loop of `period` once, then time it NREPEATS times, every run as `run!` does it (`initialize!`,
# the time loop, `finalize!`) from a copy of the same initial conditions, with `warmup` after an untimed run as in
# the benchmark suite. Only the time loop is timed
function time_period(model, period; warmup = false)
    initial_variables = initialize!(model).variables    # initial conditions, before `initialize!(simulation; period)`

    simulation = initialized_simulation(initial_variables, model, period)
    n_steps = Int(simulation.variables.prognostic.clock.n_steps)    # incl. the Euler spin-up step of Leapfrog
    compile_time = @elapsed compiled_time_steps! = @compile compile_options = SpeedyWeather.reactant_compile_options() SpeedyWeather.time_steps!(simulation, n_steps)
    @info @sprintf("%s (%d steps): compiled in %.1f s", period, n_steps, compile_time)
    if warmup
        compiled_time_steps!(simulation, n_steps)
        synchronize_device(simulation)
    end

    times, finite = Float64[], Bool[]
    for repeat in 1:NREPEATS
        simulation = initialized_simulation(initial_variables, model, period)
        GC.gc()
        synchronize_device(simulation)
        t0 = time()
        compiled_time_steps!(simulation, n_steps)
        synchronize_device(simulation)
        push!(times, time() - t0)
        finalize!(simulation)
        push!(finite, finite_state(simulation))
        sypd = model.time_stepping.Δt * n_steps / (times[end] * 365.25)
        @info @sprintf("  run %d/%d: %.2f s, %.0f SYPD, finite: %s", repeat, NREPEATS, times[end], sypd, finite[end])
    end
    return Dict("period_days" => Second(period).value / 86400, "n_steps" => n_steps,
        "compile_time" => compile_time, "times" => times, "finite" => finite)
end

spectral_grid = SpectralGrid(truncation = TRUNCATION, nlayers = NLAYERS, architecture = ReactantDevice())
model = PrimitiveWetModel(spectral_grid; feedback = nothing, output = nothing)
Δt = model.time_stepping.Δt

repository = pkgdir(SpeedyWeather)
results = Dict{String, Any}(
    "meta" => Dict(
        "date" => Dates.format(now(), "yyyy-mm-dd HH:MM"),
        "revision" => readchomp(`git -C $repository rev-parse HEAD`),
        "uncommitted" => readchomp(`git -C $repository diff --stat`),
        "speedyweather" => string(pkgversion(SpeedyWeather)),
        "reactant" => string(pkgversion(Reactant)),
        "julia" => string(VERSION),
        "device" => Reactant.XLA.device_kind(first(Reactant.devices())),
        "truncation" => TRUNCATION, "nlayers" => NLAYERS, "dt" => Δt, "nrepeats" => NREPEATS,
        "full_precision" => hasproperty(model.spectral_transform, :full_precision) ? model.spectral_transform.full_precision : nothing,
    ),
    "runs" => Any[],
)
write_results() = open(io -> JSON3.pretty(io, results), RESULTS_PATH, "w")
@info "Device $(results["meta"]["device"]), Reactant v$(results["meta"]["reactant"]), revision $(results["meta"]["revision"])"

# the short reference run first, it also warms up the device (an untimed run before its timed ones)
reference_period = Second(round(Int, Δt * (REFERENCE_TIMESTEPS + 1)))
results["reference"] = time_period(model, reference_period; warmup = true)
write_results()

for years in PERIODS_YEARS
    run = time_period(model, Year(years))
    run["years"] = years
    push!(results["runs"], run)
    write_results()
end
@info "Results in $RESULTS_PATH"

include(joinpath(@__DIR__, "plot_long_integration.jl"))
plot_long_integration(RESULTS_PATH, [joinpath(OUTDIR, "long_integration.pdf"), joinpath(OUTDIR, "long_integration.png")])
