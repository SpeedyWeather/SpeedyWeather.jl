#=
One run of the Jablonowski-Williamson baroclinic wave: one variant (architecture + spectral transform,
see `variants.jl`) at one resolution, optionally with a perturbed initial vorticity. Writes `<run>.json`
and `<run>.bin` (format in `common.jl`) into `<results-dir>/jw_T<truncation>L<nlayers>/`, `<run>` is the
variant, with `_seed<N>` for a perturbed run. One variant per process: only its backend packages are
loaded.

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl cpu --truncation 64 --nlayers 8
    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl cpu --truncation 64 --nlayers 8 --seed 1
    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/run.jl cuda --truncation 256 --nlayers 24

The model's regular `run!`, in Float32. Its `ArrayOutput` stores the grid variables in memory after
`initialize!` (day 0) and then every day; the output interval also sets Δt, so all variants take the
same time steps. Stored per day, exactly the model's values: the logarithm of surface pressure, and the
vorticity (times the radius, the model's scaling during a run) and temperature of the lowest layer.
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "One Jablonowski-Williamson run, see the comment at the top of run.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "variant"
    help = "a variant of variants.jl, e.g. cpu, cuda, reactant-gpu"
    required = true
    "--truncation"
    arg_type = Int
    default = 64
    "--nlayers"
    arg_type = Int
    default = 8
    "--seed"
    help = "0 for the unperturbed initial state, N > 0 to perturb the initial vorticity with random seed N"
    arg_type = Int
    default = 0
    "--perturbation"
    help = "relative amplitude of the perturbation (with --seed N > 0)"
    arg_type = Float64
    default = 1.0e-7
    "--days"
    arg_type = Int
    default = 15
    "--results-dir"
    default = joinpath(@__DIR__, "results")
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

include(joinpath(@__DIR__, "..", "variants.jl"))
const VARIANT_NAME = ARGUMENTS["variant"]
haskey(VARIANTS, VARIANT_NAME) || error("Unknown variant $VARIANT_NAME, variants.jl has: $(join(sort(collect(keys(VARIANTS))), ", ")).")
const VARIANT = VARIANTS[VARIANT_NAME]

# backend packages BEFORE SpeedyWeather, so that its extensions register the device array types
for package in VARIANT.packages
    @eval using $package
end
using SpeedyWeather, Dates
include(joinpath(VERIFICATION_DIRECTORY, "common.jl"))
VARIANT.setup()

report(message) = (println(Dates.format(now(), "HH:MM:SS"), " ", message); flush(stdout))

jablonowski_williamson_model(spectral_grid, spectral_transform) = PrimitiveDryModel(
    spectral_grid;
    orography = ZonalRidge(spectral_grid),
    initial_conditions = (;
        vordiv = ZonalWind(spectral_grid),
        temperature = JablonowskiTemperature(spectral_grid),
        pressure = ConstantPressure(spectral_grid),
    ),
    dynamics_only = true,
    spectral_transform,
    output = ArrayOutput(interval = Day(1), groups = (:grid,)),
    feedback = nothing,
)

# the last time step of a grid variable on the host
current_step(variable) = selectdim(Array(variable.data), ndims(variable.data), size(variable.data, ndims(variable.data)))
snapshot_fields(grid) = (
    Vector(current_step(grid.pressure)),
    Vector(current_step(grid.vorticity)[:, end]),
    Vector(current_step(grid.temperature)[:, end]),
)

function main(; truncation, nlayers, seed, perturbation, days, results_dir)
    run = seed == 0 ? VARIANT_NAME : "$(VARIANT_NAME)_seed$(seed)"
    directory = mkpath(joinpath(results_dir, "jw_T$(truncation)L$(nlayers)"))
    report("T$(truncation)L$(nlayers), variant $VARIANT_NAME ($(VARIANT.description)), seed $seed → $directory/$run.json")

    spectral_grid = SpectralGrid(; truncation, nlayers, architecture = VARIANT.architecture())
    spectral_grid.NF == Float32 || error("Number format is $(spectral_grid.NF), the verification runs are in Float32.")
    model = jablonowski_williamson_model(spectral_grid, VARIANT.transform(spectral_grid))
    simulation = initialize!(model)
    seed > 0 && perturb_vorticity!(simulation, seed, perturbation)

    run_time = @elapsed run!(simulation; period = Day(days), output = true)
    model.output.output_counter == days + 1 || error("$(model.output.output_counter) snapshots stored, expected $(days + 1).")
    snapshots = model.output.output[1:(days + 1)]   # the vector is preallocated, the counter says how many are stored

    status = "complete"
    open(joinpath(directory, "$run.bin"), "w") do binary
        for snapshot in snapshots
            fields = snapshot_fields(snapshot.grid)
            all(field -> all(isfinite, field), fields) || (status = "non-finite values")
            foreach(field -> write(binary, htol.(field)), fields)
        end
    end

    grid = spectral_grid.grid
    npoints = RingGrids.get_npoints(grid)
    meta = Dict{String, Any}(
        "run" => run, "variant" => VARIANT_NAME, "variant_label" => VARIANT.label, "seed" => seed,
        "perturbation" => seed > 0 ? Dict("relative_amplitude" => perturbation) : nothing,
        "status" => status,
        "resolution" => Dict(
            "truncation" => truncation, "nlayers" => nlayers, "grid" => string(nameof(typeof(grid))),
            "nlat_half" => grid.nlat_half, "npoints" => npoints,
        ),
        # divide a stored field by its scale to get it in its units
        "fields" => [
            Dict("name" => "pressure", "units" => "log(Pa)", "scale" => 1.0),
            Dict("name" => "vorticity", "units" => "1/s", "scale" => Float64(model.planet.radius)),
            Dict("name" => "temperature", "units" => "K", "scale" => 1.0),
        ],
        "binary" => Dict("file" => "$run.bin", "npoints" => npoints, "nfields" => 3),
        "snapshots" => Dict("count" => length(snapshots), "days" => collect(0.0:days)),
        "time_stepping" => Dict("dt_millisec" => model.time_stepping.Δt_millisec.value),
        "device" => VARIANT.device(),
        "software" => Dict("julia" => string(VERSION), "packages" => package_versions(), "git" => git_info(pkgdir(SpeedyWeather))),
    )
    write_json(joinpath(directory, "$run.json"), meta)
    report("$status after run! in $(round(run_time, digits = 1)) s (incl. compilation)")
    return meta
end

main(;
    truncation = ARGUMENTS["truncation"], nlayers = ARGUMENTS["nlayers"], seed = ARGUMENTS["seed"],
    perturbation = ARGUMENTS["perturbation"], days = ARGUMENTS["days"], results_dir = ARGUMENTS["results-dir"],
)
