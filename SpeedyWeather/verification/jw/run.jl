#=
One verification run: one case (e.g. the Jablonowski-Williamson baroclinic wave) with one variant
(architecture + spectral transform, see `variants.jl`) at one resolution, optionally with a perturbed
initial state. Writes `<run>.json` and `<run>.bin` (see `common.jl`) into
`<results-dir>/<case>_T<truncation>L<nlayers>/`. One variant per process: only the backend packages
of the chosen variant are loaded.

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl cpu --truncation 64 --nlayers 8
    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl cpu --truncation 64 --nlayers 8 --seed 1
    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl cuda --truncation 256 --nlayers 24
    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl reactant-gpu --truncation 256 --nlayers 24

The run is the model's regular `run!`, on every variant. An `ArrayOutput` (part of the case's model)
stores the grid variables in memory after `initialize!` (day 0) and after every snapshot interval;
its interval also sets Δt, so all variants take the same sequence of time steps. After the run the
stored snapshots are copied to the host and written out. No NetCDF output, no feedback. Everything
in Float32. `run.jl --help` lists the options.
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "One dynamical-core verification run, see the comment at the top of run.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "variant"
    help = "a variant of variants.jl, e.g. cpu, cuda, reactant-gpu"
    required = true
    "--case"
    help = "a case of cases.jl"
    default = "jw"
    "--truncation"
    help = "spectral truncation (1-based, e.g. 64 or 256)"
    arg_type = Int
    default = 64
    "--nlayers"
    help = "number of vertical layers"
    arg_type = Int
    default = 8
    "--seed"
    help = "0 for the unperturbed initial state, N > 0 to perturb the initial vorticity with random seed N"
    arg_type = Int
    default = 0
    "--perturbation"
    help = "relative amplitude of the perturbation of the initial vorticity (with --seed N > 0)"
    arg_type = Float64
    default = 1e-7
    "--days"
    help = "length of the run in days, default: the case's length"
    arg_type = Int
    default = 0
    "--results-dir"
    help = "directory for the results, a subdirectory per case and resolution is created"
    default = joinpath(@__DIR__, "results")
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

include(joinpath(@__DIR__, "..", "variants.jl"))
const VARIANT_NAME = ARGUMENTS["variant"]
haskey(VARIANTS, VARIANT_NAME) || error("Unknown variant $VARIANT_NAME, variants.jl has: $(join(sort(collect(keys(VARIANTS))), ", ")).")
const VARIANT = VARIANTS[VARIANT_NAME]

# flush the logs regularly, stdout redirected to a file is buffered (e.g. during long compilations)
const FLUSH_TIMER = Timer(_ -> (flush(stdout); flush(stderr)), 30; interval = 30)

# backend packages BEFORE SpeedyWeather, so that its extensions register the device array types
for package in VARIANT.packages
    @eval using $package
end
using SpeedyWeather, Dates, Printf
include(joinpath(VERIFICATION_DIRECTORY, "common.jl"))
include("cases.jl")
VARIANT.setup()
foreach(file -> include(joinpath(VERIFICATION_DIRECTORY, file)), VARIANT.include)

const CASE_NAME = ARGUMENTS["case"]
haskey(CASES, CASE_NAME) || error("Unknown case $CASE_NAME, cases.jl has: $(join(sort(collect(keys(CASES))), ", ")).")
const CASE = CASES[CASE_NAME]

report(message) = (println(Dates.format(now(), "HH:MM:SS"), " ", message); flush(stdout))

function main(; truncation, nlayers, seed, perturbation, days, results_dir)
    days = days > 0 ? days : CASE.days
    run = run_name(VARIANT_NAME, seed)
    directory = mkpath(results_subdir(results_dir, CASE_NAME, truncation, nlayers))
    json_path = joinpath(directory, "$run.json")
    binary_path = joinpath(directory, "$run.bin")
    report("$CASE_NAME T$(truncation)L$(nlayers), variant $VARIANT_NAME ($(VARIANT.description)), seed $seed → $json_path")

    # MODEL AND INITIAL STATE, on the variant's device
    setup_time = @elapsed begin
        architecture = VARIANT.architecture()
        spectral_grid = SpectralGrid(; truncation, nlayers, architecture)
        spectral_grid.NF == Float32 || error("Number format is $(spectral_grid.NF), the verification runs are in Float32.")
        model = CASE.model(spectral_grid, VARIANT.transform(spectral_grid), CASE.snapshot_interval)
        simulation = initialize!(model)
        realised_perturbation = seed > 0 ? perturb_vorticity!(simulation, seed, perturbation) : 0.0
    end
    report(@sprintf("model and initial state on %s in %.1f s", typeof(architecture), setup_time))
    device = VARIANT.device()
    report("device: $device")
    report("transform: $(transform_options(model.spectral_transform))")
    seed > 0 && report(@sprintf("perturbed the initial vorticity, seed %d, relative %.3g (requested %.3g)", seed, realised_perturbation, perturbation))

    # RUN, with the snapshots stored by the ArrayOutput
    (; clock) = simulation.variables.prognostic
    start_time = DateTime(clock.time)
    run_time = @elapsed run!(simulation; period = Day(days), output = true)
    output = model.output
    Δt = model.time_stepping.Δt_millisec
    interval = Millisecond(CASE.snapshot_interval)
    steps_per_snapshot = output.output_every_n_steps
    steps_per_snapshot * Δt == interval || error("$steps_per_snapshot steps of Δt = $Δt are not the snapshot interval $interval.")
    nsnapshots = Millisecond(Day(days)) ÷ interval
    n_steps, spin_up_steps = Int(clock.n_steps), Int(clock.n_steps) - Int(clock.n_time_steps)
    spin_up_steps + nsnapshots * steps_per_snapshot == n_steps ||
        error("Steps don't add up: $spin_up_steps + $nsnapshots × $steps_per_snapshot ≠ $n_steps.")
    output.output_counter == nsnapshots + 1 || error("$(output.output_counter) snapshots stored, expected $(nsnapshots + 1).")
    DateTime(clock.time) == start_time + Day(days) || error("Clock at $(DateTime(clock.time)) after the run, expected $(start_time + Day(days)).")
    report(@sprintf("run! in %.1f s: Δt = %s, %d spin-up step(s), then %d × %d steps", run_time, Δt, spin_up_steps, nsnapshots, steps_per_snapshot))

    # RESULTS FILES: the stored snapshots copied to the host
    grid = model.spectral_grid.grid
    fields = CASE.fields(model)
    weights = area_weights(string(nameof(typeof(grid))), grid.nlat_half)
    snapshots = Dict{String, Any}(
        "count" => 0, "days" => Float64[], "clock_times" => String[], "step_counters" => Int[],
        "global_mean_surface_pressure_hPa" => Float64[],
    )
    status = "complete"
    write_time = @elapsed open(binary_path, "w") do binary
        for k in 0:nsnapshots
            values = CASE.snapshot(output.output[k + 1].grid)
            foreach(field -> write(binary, htol.(field)), values)
            snapshot_time = start_time + k * interval
            surface_pressure = exp.(Float64.(values[1])) ./ 100  # hPa
            push!(snapshots["days"], (snapshot_time - start_time) / Millisecond(Day(1)))
            push!(snapshots["clock_times"], string(snapshot_time))
            push!(snapshots["step_counters"], k == 0 ? 0 : spin_up_steps + k * steps_per_snapshot)
            push!(snapshots["global_mean_surface_pressure_hPa"], mean_area(surface_pressure, weights))
            snapshots["count"] += 1
            all(field -> all(isfinite, field), values) || (status = "non-finite values")
            report(
                @sprintf(
                    "day %5.2f: surface pressure mean %.4f hPa, min %.2f hPa; lowest-layer temperature %.2f-%.2f K",
                    snapshots["days"][end], snapshots["global_mean_surface_pressure_hPa"][end],
                    minimum(surface_pressure), extrema(values[3])...
                )
            )
        end
    end

    meta = Dict{String, Any}(
        "run" => run, "case" => CASE_NAME, "case_description" => CASE.description,
        "variant" => VARIANT_NAME, "variant_label" => get(VARIANT, :label, VARIANT_NAME),
        "variant_description" => VARIANT.description, "seed" => seed,
        "perturbation" => seed > 0 ? Dict(
                "field" => "vorticity", "relative_amplitude" => perturbation, "realised_relative_norm" => realised_perturbation,
                "method" => "perturb_vorticity! in common.jl: additive, normal, all harmonics of degree 1 to truncation, all layers",
            ) : nothing,
        "status" => status,
        "resolution" => Dict(
            "truncation" => truncation, "nlayers" => nlayers, "grid" => string(nameof(typeof(grid))),
            "nlat_half" => grid.nlat_half, "npoints" => length(weights), "NF" => string(model.spectral_grid.NF),
        ),
        "architecture" => string(typeof(architecture)), "device" => device,
        "transform" => transform_options(model.spectral_transform),
        "time_stepping" => Dict(
            "stepper" => string(nameof(typeof(model.time_stepping))), "dt_millisec" => Δt.value,
            "spin_up_steps" => spin_up_steps, "steps_per_snapshot" => steps_per_snapshot,
            "snapshot_interval_millisec" => interval.value, "planned_snapshots" => nsnapshots,
            "n_steps" => n_steps, "steps_taken" => n_steps, "start_time" => string(start_time),
        ),
        "fields" => fields,
        "binary" => Dict(
            "file" => basename(binary_path), "dtype" => "Float32", "byte_order" => "little",
            "dims" => ["point", "field", "snapshot"], "npoints" => length(weights), "nfields" => length(fields),
        ),
        "snapshots" => snapshots,
        "software" => Dict(
            "julia" => string(VERSION), "packages" => package_versions(),
            "git" => git_info(pkgdir(SpeedyWeather)),
            "speedyweather_path" => pkgdir(SpeedyWeather),
        ),
        "environment" => Dict(
            "hostname" => gethostname(), "julia_threads" => Threads.nthreads(), "date" => string(now()),
            "slurm_job_id" => get(ENV, "SLURM_JOB_ID", ""),
            "XLA_FLAGS" => get(ENV, "XLA_FLAGS", ""), "NVIDIA_TF32_OVERRIDE" => get(ENV, "NVIDIA_TF32_OVERRIDE", ""),
        ),
        # for information only; run! includes Julia's compilation of the first time step and, on Reactant,
        # the compilation of the time loop
        "timing_s" => Dict("setup" => setup_time, "run" => run_time, "write_snapshots" => write_time),
    )
    write_json(json_path, meta)
    report("$status: $json_path")
    return meta
end

main(;
    truncation = ARGUMENTS["truncation"], nlayers = ARGUMENTS["nlayers"], seed = ARGUMENTS["seed"],
    perturbation = ARGUMENTS["perturbation"], days = ARGUMENTS["days"], results_dir = ARGUMENTS["results-dir"],
)
close(FLUSH_TIMER)
