#=
Transform batching on the GPU: how much faster the dynamical core is because it transforms many
layer-variables in one call ("batched", the default) instead of one variable at a time ("split").

    julia --threads=1 --project=SpeedyWeather/benchmark SpeedyWeather/verification/batching/run_batching.jl
    julia --threads=1 --project=SpeedyWeather/benchmark SpeedyWeather/verification/batching/run_batching.jl \
        --truncations 32,128 --repeats 2 --length 0.1 --results-dir /tmp/batching

The PrimitiveWetModel on CUDA in Float32 with physics, as in the PrimitiveWet resolution sweep of the
benchmarks, with the `SpectralTransform` and FFTs as its Fourier transform (`dft_bands = 0`), or with `--dft`
the truncated DFT in bands, the model's default Fourier transform on the GPU; the Legendre transform is the
default of the truncation in both. Two arms per resolution, built from one SpectralGrid:

  batched   SpectralTransform(spectral_grid): the GPU default `transform_batch`. Every call is one
            batched transform (with FFTs also a K that was not planned in advance: planned on its first call).
  split     SpectralTransform(spectral_grid; transform_batch = [1, nlayers]) plus the methods of
            `SpeedyTransforms._needs_chunking` and `_largest_planned_batch` below: a call of more than one
            column with another K than nlayers is split into chunks of nlayers and 1 columns
            (`_transform_chunked!`, the CPU's path), i.e. one transform per variable, e.g. the 73 = 9×8 + 1
            columns of the PrimitiveWet tendencies become 10 calls. The chunks are those of the FFT plans of
            `transform_batch` on the CPU, given here explicitly: the DFT has no FFT plans.

Timing as `run_benchmark!` in SpeedyWeather/benchmark/benchmark_suite.jl, whose helpers are reused (the
same steps, warm-up, reset to the same initial state in the warm-up's buffers so the captured CUDA graphs
are replayed): `--repeats` timed runs per arm and round, `--rounds` rounds, the order of the arms swapped
in every other round. Before timing, both arms and the CPU model run `--check-steps` steps from the same
initial state and their prognostic variables are compared to the batched arm: the split must only change
rounding, i.e. differ from the batched arm no more than the CPU model does.

One results file per resolution, `<results-dir>/T<truncation>L<nlayers>.json` (`--results-dir`, default
`batching/results/`, with `--dft` `batching/results/dft/`). A resolution whose file
exists is skipped (the job can be requeued), unless `--overwrite`. `run_batching.jl --help` lists the options.
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "Transform batching on the GPU, see the comment at the top of run_batching.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "--truncations"
    help = "comma-separated spectral truncations (1-based), default: the PrimitiveWet sweep of the benchmarks with --hi-res"
    default = "32,43,64,86,128,171,256,342,512"
    "--nlayers"
    help = "number of vertical layers"
    arg_type = Int
    default = 8
    "--repeats"
    help = "timed runs per arm and round"
    arg_type = Int
    default = 10
    "--rounds"
    help = "rounds of timed runs, the order of the arms is swapped in every other round"
    arg_type = Int
    default = 2
    "--length"
    help = "multiplier of the steps of a timed run (`n_timesteps` in benchmark_suite.jl), 2 as the paper benchmarks (--length 2)"
    arg_type = Float64
    default = 2.0
    "--check-steps"
    help = "steps of the correctness check (both arms and the CPU model from the same initial state)"
    arg_type = Int
    default = 10
    "--results-dir"
    help = "directory for the results files, default: batching/results, with --dft batching/results/dft (where report_batching.jl reads them)"
    "--overwrite"
    help = "run resolutions whose results file exists again"
    action = :store_true
    "--dft"
    help = "with the truncated DFT in bands as the Fourier transform (the model's default on the GPU) instead of FFTs"
    action = :store_true
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

using CUDA                  # before SpeedyWeather, so that its extensions register CuArray
using SpeedyWeather
using Printf, Statistics, Dates
import JSON3

include(joinpath(@__DIR__, "..", "variants.jl"))    # VERIFICATION_DIRECTORY, cuda_device
include(joinpath(@__DIR__, "..", "common.jl"))      # git_info, package_versions, transform_options, write_json
# n_timesteps, n_steps_run, reset_simulation!: the same steps and resets as the benchmarks
include(joinpath(@__DIR__, "..", "..", "benchmark", "benchmark_suite.jl"))

const ARMS = (:batched, :split)
const ARM_DESCRIPTIONS = Dict(
    :batched => "SpectralTransform with the GPU default transform_batch: every call is one batched transform",
    :split => "SpectralTransform with transform_batch = [1, nlayers] and chunking: one transform per variable",
)

# THE SPLIT ARM: chunk the calls of the split transforms like on the CPU. Only the transforms in this
# dictionary (transform => nlayers, the columns of one variable) are split, those of the batched arm keep the
# default behaviour. New methods, more specific than those for `::SpectralTransform`: a call of K > 1 columns
# other than nlayers is chunked, into chunks of nlayers columns and the rest one by one (on the CPU these are
# the batch sizes of the FFT plans of `transform_batch = [1, nlayers]`; the DFT has no FFT plans). The batch
# sizes that were chunked are recorded, to check that the chunking took effect.
const SPLIT_TRANSFORMS = IdDict{Any, Int}()
const CHUNKED_BATCHES = IdDict{Any, Set{Int}}()
const GPUSpectralTransform = SpeedyWeather.SpeedyTransforms.SpectralTransform{NF, <:SpeedyWeather.SpeedyTransforms.GPU} where {NF}

@inline function SpeedyWeather.SpeedyTransforms._needs_chunking(K::Integer, S::GPUSpectralTransform)
    chunk = get(SPLIT_TRANSFORMS, S, 0)
    chunked = chunk > 0 && K > 1 && K != chunk
    chunked && push!(get!(Set{Int}, CHUNKED_BATCHES, S), K)
    return chunked
end

function SpeedyWeather.SpeedyTransforms._largest_planned_batch(K_total::Integer, S::GPUSpectralTransform)
    chunk = get(SPLIT_TRANSFORMS, S, 0)
    chunk > 0 && return chunk <= K_total ? chunk : 1
    return invoke(SpeedyWeather.SpeedyTransforms._largest_planned_batch, Tuple{Integer, SpeedyWeather.SpeedyTransforms.SpectralTransform}, K_total, S)
end

# the batch sizes that `transform` split into chunks
chunked_batches(transform) = sort!(collect(get(CHUNKED_BATCHES, transform, Set{Int}())))

"""The two models of one resolution, from one SpectralGrid, differing only in their transform."""
function build_models(truncation::Integer, nlayers::Integer)
    architecture = SpeedyWeather.GPU()
    spectral_grid = SpectralGrid(; truncation, nlayers, architecture)
    # with FFTs (`dft_bands = 0`), or with `--dft` the default: the truncated DFT in bands
    fourier = ARGUMENTS["dft"] ? (;) : (; dft_bands = 0)
    batched = SpectralTransform(spectral_grid; fourier...)
    split = SpectralTransform(spectral_grid; fourier..., transform_batch = [1, nlayers])
    ARGUMENTS["dft"] == !isnothing(batched.dft_bands) == !isnothing(split.dft_bands) ||
        error("The transforms are not those of `--dft` = $(ARGUMENTS["dft"]).")
    SPLIT_TRANSFORMS[split] = nlayers
    # Feedback(verbose = true) as in the benchmarks (`run_benchmark!`)
    model(transform) = PrimitiveWetModel(spectral_grid; spectral_transform = transform, feedback = Feedback(verbose = true))
    return spectral_grid, (; batched = model(batched), split = model(split))
end

"""Initialize, warm up and prepare the timed runs of `model`, as `run_benchmark!`: the simulation of
the warm-up (stepped in every timed run, its CUDA graphs replayed), the initial state of every timed
run, the period and the number of steps of a timed run (incl. the spin-up step)."""
function prepare(model, truncation::Integer, nlayers::Integer, multiplier::Real)
    simulation = initialize!(model)
    nsteps = n_timesteps(truncation, nlayers, multiplier)
    period = Second(round(Int, model.time_stepping.Δt * (nsteps + 1)))
    nsteps_run = n_steps_run(model, period)

    warmup_period = Second(round(Int, model.time_stepping.Δt * 3))
    initialize!(simulation; period = warmup_period)
    SpeedyWeather.time_stepping!(simulation)
    finalize!(simulation)
    synchronize(model.architecture)

    initial_simulation = initialize!(model)
    initialize!(initial_simulation; period)
    return (; model, simulation, initial_variables = initial_simulation.variables, period, nsteps_run)
end

"""`repeats` timed runs of an arm prepared by `prepare`, wall-clock seconds of each, as `run_benchmark!`."""
function timed_runs(arm, repeats::Integer)
    (; model, simulation, initial_variables) = arm
    times = Float64[]
    for _ in 1:repeats
        reset_simulation!(model.architecture, simulation, initial_variables, model)
        GC.gc()
        initialize!(model.feedback, simulation.variables, model)    # a new progress meter
        synchronize(model.architecture)
        t0 = time()
        SpeedyWeather.time_stepping!(simulation)
        synchronize(model.architecture)
        push!(times, time() - t0)
        finalize!(simulation)
    end
    return times
end

"""Differences of `other` to `reference` (arrays of the same size, on the host): bitwise identical,
relative l2 and relative maximum difference, all finite."""
function difference_measures(reference, other)
    difference = Float64.(abs.(reference .- other))
    return Dict(
        "bitwise_identical" => reference == other,
        "relative_l2" => sqrt(sum(abs2, difference)) / sqrt(sum(abs2, Float64.(abs.(reference)))),
        "relative_max" => maximum(difference) / maximum(abs, reference),
        "all_finite" => all(isfinite, reference) && all(isfinite, other),
    )
end

"""Run both arms and the CPU model (as yardstick: the CUDA model with batched transforms is within
the noise floor of the CPU, see jw/) `steps` steps from the same initial state, the CPU model's initial
conditions. The arms step the buffers of their timed runs, so no new CUDA graphs. Returns the
differences of the prognostic variables (all leapfrog steps) of the split arm and of the CPU model to
the batched arm."""
function compare_arms(prepared, steps::Integer, truncation::Integer, nlayers::Integer)
    cpu_grid = SpectralGrid(; truncation, nlayers, architecture = SpeedyWeather.CPU())
    cpu_model = PrimitiveWetModel(cpu_grid; spectral_transform = SpectralTransform(cpu_grid), feedback = Feedback(verbose = false))
    initial = initialize!(cpu_model)                # the model's initial conditions, unscaled
    simulations = (; cpu = initialize!(cpu_model), batched = prepared.batched.simulation, split = prepared.split.simulation)
    for simulation in simulations
        copy!(simulation.variables, initial.variables)  # also from the host to the GPU
        initialize!(simulation; steps)              # scales and transforms with the model's own transform
        SpeedyWeather.time_stepping!(simulation)
        finalize!(simulation)
    end
    prognostic(simulation, name) = Array(getproperty(simulation.variables.prognostic, name).data)
    differences = Dict{String, Any}("split_vs_batched" => Dict{String, Any}(), "cpu_vs_batched" => Dict{String, Any}())
    for name in (:vorticity, :divergence, :temperature, :humidity, :pressure)
        reference = prognostic(simulations.batched, name)
        differences["split_vs_batched"][String(name)] = difference_measures(reference, prognostic(simulations.split, name))
        differences["cpu_vs_batched"][String(name)] = difference_measures(reference, prognostic(simulations.cpu, name))
    end
    return differences
end

function difference_summary(differences)
    return join(
        (
            @sprintf("%s %.2e / %.2e%s", name, d["relative_l2"], d["relative_max"], d["bitwise_identical"] ? " (bitwise)" : "")
                for (name, d) in sort!(collect(differences), by = first)
        ), ", "
    )
end

"""Batch sizes K a transform has FFT plans for (pre-planned and planned on first use)."""
planned_batches(transform) = sort!(collect(keys(transform.rfft_plans_batched)))

"""Number of captured CUDA graphs per planned batch size, forward and inverse."""
function graph_counts(transform)
    Transforms = SpeedyWeather.SpeedyTransforms
    counts = Dict{String, Any}()
    for K in planned_batches(transform)
        cache = get(Transforms.GRAPH_CACHES, Transforms.cache_key(transform, K), nothing)
        isnothing(cache) && continue
        counts[string(K)] = Dict("forward" => length(cache.forward_execs), "inverse" => length(cache.inverse_execs))
    end
    return counts
end

sypd(Δt, nsteps, time) = Δt * nsteps / (time * 365.25)     # as `run_benchmark!`

function run_resolution(truncation::Integer, nlayers::Integer, results_path::AbstractString)
    started = now()
    spectral_grid, models = build_models(truncation, nlayers)
    @info "T$(truncation)L$(nlayers): preparing both arms" nlat = spectral_grid.nlat Δt = models.batched.time_stepping.Δt
    prepared = NamedTuple{ARMS}(Tuple(prepare(models[arm], truncation, nlayers, ARGUMENTS["length"]) for arm in ARMS))
    prepared.batched.nsteps_run == prepared.split.nsteps_run || error("The arms take different numbers of steps.")

    check = compare_arms(prepared, ARGUMENTS["check-steps"], truncation, nlayers)
    for (key, label) in (("split_vs_batched", "split vs batched"), ("cpu_vs_batched", "CPU vs batched"))
        @info "T$(truncation)L$(nlayers): $label after $(ARGUMENTS["check-steps"]) steps, relative l2 / max: $(difference_summary(check[key]))"
        all(d["all_finite"] for d in values(check[key])) || error("Non-finite prognostic variables in the correctness check ($label).")
    end

    # timed runs, order of the arms swapped in every other round
    times = Dict(arm => Vector{Float64}[] for arm in ARMS)
    orders = Vector{String}[]
    for round in 1:ARGUMENTS["rounds"]
        order = isodd(round) ? ARMS : reverse(ARMS)
        push!(orders, collect(String.(order)))
        for arm in order
            push!(times[arm], timed_runs(prepared[arm], ARGUMENTS["repeats"]))
            @info @sprintf(
                "T%dL%d round %d %-7s median %.3g s (fastest %.3g s, slowest %.3g s)", truncation, nlayers,
                round, arm, median(times[arm][end]), minimum(times[arm][end]), maximum(times[arm][end])
            )
        end
    end

    # the override must affect the split arm and only the split arm: the split arm chunked the largest batch
    # (the 9 nlayers + 1 columns of the tendencies), the batched arm nothing; with FFTs the split arm has plans
    # only for 1 and nlayers, the batched one up to 9 nlayers + 1 columns
    chunked = Dict(arm => chunked_batches(models[arm].spectral_transform) for arm in ARMS)
    (9nlayers + 1) in chunked[:split] || error("Split transform chunked $(chunked[:split]), expected $(9nlayers + 1) among them: the chunking did not take effect.")
    isempty(chunked[:batched]) || error("Batched transform chunked $(chunked[:batched]), expected none.")
    batches = Dict(arm => planned_batches(models[arm].spectral_transform) for arm in ARMS)
    if !ARGUMENTS["dft"]
        batches[:split] == [1, nlayers] || error("Split transform has plans for $(batches[:split]), expected [1, $nlayers]: the chunking did not take effect.")
        maximum(batches[:batched]) == 9nlayers + 1 || error("Batched transform has plans for $(batches[:batched]), expected up to $(9nlayers + 1).")
    end

    Δt = models.batched.time_stepping.Δt
    nsteps = prepared.batched.nsteps_run
    median_time(arm) = median(reduce(vcat, times[arm]))
    arms = Dict{String, Any}()
    for arm in ARMS
        all_times = reduce(vcat, times[arm])
        transform = models[arm].spectral_transform
        arms[String(arm)] = Dict(
            "description" => ARM_DESCRIPTIONS[arm],
            "transform" => transform_options(transform),
            "transform_batch" => arm == :batched ? spectral_grid.transform_batch : [1, nlayers],
            "planned_batches" => batches[arm],      # batch sizes with FFT plans (none with the DFT)
            "chunked_batches" => chunked[arm],      # batch sizes that were split into chunks
            "graphs" => graph_counts(transform),
            "times_s" => times[arm],
            "median_time_s" => median(all_times),
            "SYPD" => sypd(Δt, nsteps, median(all_times)),
            "SYPD_slowest" => sypd(Δt, nsteps, maximum(all_times)),
            "SYPD_fastest" => sypd(Δt, nsteps, minimum(all_times)),
            "SYPD_per_round" => [sypd(Δt, nsteps, median(t)) for t in times[arm]],
        )
    end
    speedup = median_time(:split) / median_time(:batched)
    speedup_per_round = [median(s) / median(b) for (s, b) in zip(times[:split], times[:batched])]
    @info @sprintf(
        "T%dL%d: batched %.4g SYPD, split %.4g SYPD, speedup from batching %.3g (rounds: %s)", truncation, nlayers,
        arms["batched"]["SYPD"], arms["split"]["SYPD"], speedup, join((@sprintf("%.3g", s) for s in speedup_per_round), ", ")
    )

    result = Dict(
        "experiment" => "transform batching on the GPU, see SpeedyWeather/verification/batching/run_batching.jl",
        "status" => "complete",
        "started" => string(started),
        "finished" => string(now()),
        "hostname" => gethostname(),
        "device" => cuda_device(),
        "julia" => string(VERSION),
        "threads" => Threads.nthreads(),
        "git" => git_info(VERIFICATION_DIRECTORY),
        "packages" => package_versions(),
        "settings" => Dict(
            "repeats" => ARGUMENTS["repeats"], "rounds" => ARGUMENTS["rounds"], "length" => ARGUMENTS["length"],
            "check_steps" => ARGUMENTS["check-steps"], "orders" => orders,
            "fourier" => ARGUMENTS["dft"] ? "dft" : "fft",      # the Fourier transform of both arms
        ),
        "model" => "PrimitiveWetModel",
        "NF" => string(spectral_grid.NF),
        "grid" => string(nameof(typeof(spectral_grid.grid))),
        "truncation" => truncation,
        "nlayers" => nlayers,
        "nlat" => spectral_grid.nlat,
        "dt_s" => Δt,
        "period_s" => Second(prepared.batched.period).value,
        "steps" => nsteps,
        "arms" => arms,
        "speedup" => speedup,
        "speedup_per_round" => speedup_per_round,
        "check" => Dict("steps" => ARGUMENTS["check-steps"], "initial_state" => "CPU model's initial conditions", check...),
    )
    write_json(results_path, result)
    @info "Wrote $results_path"
    return nothing
end

"""Free the device memory of a finished resolution: its models are out of scope, the cached CUDA graphs
hold on to their transforms though, as in the benchmarks' `free_memory!`."""
function free_memory!()
    empty!(SPLIT_TRANSFORMS)
    empty!(CHUNKED_BATCHES)
    SpeedyWeather.SpeedyTransforms.clear_fourier_graph_cache!(SpeedyWeather.GPU())
    return nothing
end

function main()
    truncations = parse.(Int, split(ARGUMENTS["truncations"], ","))
    nlayers = ARGUMENTS["nlayers"]
    results_dir = something(ARGUMENTS["results-dir"], joinpath(@__DIR__, "results", ARGUMENTS["dft"] ? "dft" : ""))
    mkpath(results_dir)
    @info "Transform batching on $(cuda_device()), Julia $(VERSION) with $(Threads.nthreads()) thread(s)" truncations nlayers ARGUMENTS
    flush_timer = Timer(_ -> (flush(stdout); flush(stderr)), 60; interval = 60)     # logs of SLURM jobs are buffered
    for truncation in truncations
        results_path = joinpath(results_dir, "T$(truncation)L$(nlayers).json")
        if isfile(results_path) && !ARGUMENTS["overwrite"]
            @info "Skipping T$(truncation)L$(nlayers), $results_path exists"
            continue
        end
        run_resolution(truncation, nlayers, results_path)
        free_memory!()
        flush(stdout); flush(stderr)
    end
    close(flush_timer)
    return nothing
end

main()
