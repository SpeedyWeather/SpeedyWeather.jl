#=
The spectral transforms on the GPU: how long a complete spectral transform (Legendre and Fourier transform)
takes with each of the three Fourier transforms that the SpectralTransform has with CUDA, and with the
MatrixSpectralTransform. Only the transform is timed, not a model.

    julia --threads=1 --project=SpeedyWeather/benchmark SpeedyWeather/verification/fourier/run_fourier.jl
    julia --threads=1 --project=SpeedyWeather/benchmark SpeedyWeather/verification/fourier/run_fourier.jl \
        --truncations 32,128 --repeats 2 --results-dir /tmp/fourier

The transform of a model on CUDA in Float32 (built from the model's SpectralGrid with `--nlayers` layers, 8
by default), of four types. Three are the SpectralTransform and differ only in its Fourier transform (the
Legendre transform is the default of the truncation in all), the fourth is the other transform a model can
use:

  fft          SpectralTransform(spectral_grid; dft_bands = 0, gpu_graphs = false): one cuFFT per latitude
               ring and hemisphere, every one launched on its own
  fft_graphs   SpectralTransform(spectral_grid; dft_bands = 0, gpu_graphs = true): the same FFTs, recorded
               into CUDA graphs and replayed with one launch per transform
  dft          SpectralTransform(spectral_grid; dft_bands = default number of bands): the truncated discrete
               Fourier transform in bands of rings, batched matrix products of cuBLAS (the default up to T1024)
  matrix       MatrixSpectralTransform(spectral_grid): the whole transform as one dense matrix per direction,
               one matrix product of cuBLAS per transform. Its matrices grow with the fourth power of the
               truncation (5 GB at T128, 17 GB at T171, 82 GB at T256 in Float32): it is left out of a
               truncation where they need more than half the memory of the device

Timed are transforms of two numbers of layers, each as one batched call as in the model: 9 nlayers + 1 (73 for
8 layers, all tendencies of the PrimitiveWetModel at once, the largest transform of a time step) and nlayers
(8, one variable). Per transform type the same arrays are transformed every time, as in a model, so that the CUDA graphs
captured on the first call are replayed. A timed run is `calls` transforms from spectral to grid and then
`calls` transforms from grid to spectral, each timed with one synchronisation of the device at its end;
`calls` is the same for all transform types of a resolution (about half a second with the slowest). There are `--repeats`
timed runs per transform type and round and `--rounds` rounds, the order of the transform types rotates from round to round.
Before timing, every transform type and the CPU transform take the same coefficients to the grid and back, and
their results are compared to the transform type `fft_graphs`: the FFTs without graphs are the same computation, the DFT
and the matrix transform must only differ in rounding, i.e. by about as much as the CPU transform does.

One results file per truncation, `<results-dir>/T<truncation>L<nlayers>.json`, with both numbers of layers. A
truncation whose file exists is skipped (the job can be requeued), unless `--overwrite`.
`run_fourier.jl --help` lists the options. `report_fourier.jl` makes the tables and the figures.
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "The spectral transforms on the GPU, see the comment at the top of run_fourier.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "--truncations"
    help = "comma-separated spectral truncations (1-based), default: the PrimitiveWet sweep of the benchmarks with --hi-res"
    default = "32,43,64,86,128,171,256,342,512"
    "--nlayers"
    help = "number of vertical layers of the model whose transform is timed; transforms of 9 nlayers + 1 and of nlayers layers"
    arg_type = Int
    default = 8
    "--repeats"
    help = "timed runs per transform type and round"
    arg_type = Int
    default = 10
    "--rounds"
    help = "rounds of timed runs, the order of the transform types rotates from round to round"
    arg_type = Int
    default = 3
    "--results-dir"
    help = "directory for the results files"
    default = joinpath(@__DIR__, "results")
    "--overwrite"
    help = "run truncations whose results file exists again"
    action = :store_true
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

using CUDA                  # before SpeedyWeather, so that its extensions register CuArray
using SpeedyWeather
using Printf, Statistics, Dates
import SpeedyWeather: on_architecture, synchronize
import JSON3

include(joinpath(@__DIR__, "..", "variants.jl"))    # VERIFICATION_DIRECTORY, cuda_device
include(joinpath(@__DIR__, "..", "common.jl"))      # git_info, package_versions, transform_options, write_json

const TRANSFORM_TYPES = (:fft, :fft_graphs, :dft, :matrix)
const REFERENCE_TRANSFORM_TYPE = :fft_graphs       # the correctness check compares the others and the CPU transform to it
const TRANSFORM_TYPE_DESCRIPTIONS = Dict(
    :fft => "SpectralTransform with dft_bands = 0, gpu_graphs = false: one cuFFT per ring and hemisphere, launched one by one",
    :fft_graphs => "SpectralTransform with dft_bands = 0, gpu_graphs = true: the cuFFTs of the rings replayed from CUDA graphs",
    :dft => "SpectralTransform with dft_bands > 0: truncated DFT in bands of rings, batched matrix products of cuBLAS",
    :matrix => "MatrixSpectralTransform: one dense matrix per direction for the whole transform, one matrix product of cuBLAS",
)
const TARGET_SECONDS = 0.5      # `calls` is set so that a direction of a timed run takes about this long with the transform type fft
const MATRIX_MEMORY_SHARE = 0.5 # the transform type matrix is run where its two matrices need at most this share of the device memory

"""The transform of a transform type on `spectral_grid`, as a model on that grid builds it (scratch memory and FFT
plans for all transforms of a time step). The number of bands of the DFT is that of the default for the
truncation, also above the truncation up to which the DFT is the default."""
function build_transform(transform_type::Symbol, spectral_grid)
    transform_type == :fft && return SpectralTransform(spectral_grid; dft_bands = 0, gpu_graphs = false)
    transform_type == :fft_graphs && return SpectralTransform(spectral_grid; dft_bands = 0, gpu_graphs = true)
    transform_type == :dft && return SpectralTransform(spectral_grid; dft_bands = SpeedyWeather.SpeedyTransforms.default_bands(spectral_grid.spectrum))
    transform_type == :matrix && return MatrixSpectralTransform(spectral_grid)
    error("Unknown transform type $transform_type.")
end

"""Bytes of the two matrices of the MatrixSpectralTransform on `spectral_grid`: the real and the imaginary
parts of all harmonics times all grid points, for each direction."""
function matrix_transform_bytes(spectral_grid)
    nharmonics = SpeedyWeather.LowerTriangularArrays.nonzeros(spectral_grid.spectrum)
    npoints = SpeedyWeather.RingGrids.get_npoints(spectral_grid.grid)
    return 2 * 2 * nharmonics * npoints * sizeof(spectral_grid.NF)
end

"""`calls` transforms from spectral to grid, then `calls` from grid to spectral, each direction timed with
one synchronisation of the device at its end. Returns the seconds per transform of both. `field` and
`coeffs` are overwritten."""
function timed_run!(field, coeffs, transform, calls::Integer)
    architecture = transform.architecture
    GC.gc()
    synchronize(architecture)
    start = time_ns()
    for _ in 1:calls
        transform!(field, coeffs, transform)
    end
    synchronize(architecture)
    to_grid = (time_ns() - start) / 1.0e9 / calls

    start = time_ns()
    for _ in 1:calls
        transform!(coeffs, field, transform)
    end
    synchronize(architecture)
    to_spectral = (time_ns() - start) / 1.0e9 / calls
    return to_grid, to_spectral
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

"""Number of captured CUDA graphs of the FFTs of `layers` layers, from grid to spectral (forward) and
back (inverse); zero without graphs, for the DFT and for the matrix transform, which have no FFT plans."""
function graph_counts(transform, layers::Integer)
    Transforms = SpeedyWeather.SpeedyTransforms
    transform isa SpectralTransform && haskey(transform.rfft_plans_batched, layers) || return Dict("forward" => 0, "inverse" => 0)
    cache = get(Transforms.GRAPH_CACHES, Transforms.cache_key(transform, layers), nothing)
    isnothing(cache) && return Dict("forward" => 0, "inverse" => 0)
    return Dict("forward" => length(cache.forward_execs), "inverse" => length(cache.inverse_execs))
end

"""The transforms of `layers` layers with every transform type of `transforms` (transform type => transform, in the order of
`TRANSFORM_TYPES`): the correctness check, then the timed runs."""
function run_layers(transforms, cpu_transform, layers::Integer, label::AbstractString)
    transform_types = [transform_type for transform_type in TRANSFORM_TYPES if haskey(transforms, transform_type)]
    architecture = transforms[REFERENCE_TRANSFORM_TYPE].architecture
    NF = eltype(cpu_transform)
    # the same coefficients for all, and the arrays every transform type transforms in all its calls
    initial_coeffs = rand(Complex{NF}, cpu_transform.spectrum, layers)
    coeffs = Dict(transform_type => on_architecture(architecture, copy(initial_coeffs)) for transform_type in transform_types)
    fields = Dict(transform_type => on_architecture(architecture, zeros(NF, cpu_transform.grid, layers)) for transform_type in transform_types)

    # CHECK: to the grid and back, with every transform type and on the CPU; also compiles, plans and captures the graphs
    cpu_field = transform(initial_coeffs, cpu_transform)
    cpu_coeffs = transform(cpu_field, cpu_transform)
    results = Dict{Symbol, Any}(:cpu => (Array(cpu_field.data), Array(cpu_coeffs.data)))
    for transform_type in transform_types
        transform!(fields[transform_type], coeffs[transform_type], transforms[transform_type])
        grid_result = Array(fields[transform_type].data)
        transform!(coeffs[transform_type], fields[transform_type], transforms[transform_type])
        results[transform_type] = (grid_result, Array(coeffs[transform_type].data))
        copyto!(coeffs[transform_type].data, initial_coeffs.data)       # the same input for the timed runs
    end
    check = Dict{String, Any}()
    for other in (:cpu, transform_types...)
        other == REFERENCE_TRANSFORM_TYPE && continue
        check["$(other)_vs_$(REFERENCE_TRANSFORM_TYPE)"] = Dict(
            "to_grid" => difference_measures(results[REFERENCE_TRANSFORM_TYPE][1], results[other][1]),
            "to_spectral" => difference_measures(results[REFERENCE_TRANSFORM_TYPE][2], results[other][2]),
        )
    end
    for (comparison, differences) in sort!(collect(check), by = first)
        summary = join((@sprintf("%s %.2e%s", direction, d["relative_l2"], d["bitwise_identical"] ? " (bitwise)" : "") for (direction, d) in sort!(collect(differences), by = first)), ", ")
        @info "$label: $comparison, relative l2 difference: $summary"
        all(d["all_finite"] for d in values(differences)) || error("Non-finite results in the correctness check ($comparison).")
    end

    # warm up (the graphs captured above are replayed from here on), then the number of calls of a timed run
    # from the slowest transform type
    for transform_type in transform_types
        timed_run!(fields[transform_type], coeffs[transform_type], transforms[transform_type], 3)
    end
    slowest = maximum(timed_run!(fields[:fft], coeffs[:fft], transforms[:fft], 5))
    calls = clamp(round(Int, TARGET_SECONDS / slowest), 10, 2000)

    # TIMED RUNS, the order of the transform types rotated from round to round
    times = Dict(transform_type => (to_grid = Vector{Float64}[], to_spectral = Vector{Float64}[]) for transform_type in transform_types)
    orders = Vector{String}[]
    for round in 1:ARGUMENTS["rounds"]
        order = circshift(transform_types, 1 - round)
        push!(orders, String.(order))
        for transform_type in order
            runs = [timed_run!(fields[transform_type], coeffs[transform_type], transforms[transform_type], calls) for _ in 1:ARGUMENTS["repeats"]]
            push!(times[transform_type].to_grid, first.(runs))
            push!(times[transform_type].to_spectral, last.(runs))
        end
    end

    milliseconds(runs) = 1000 * median(reduce(vcat, runs))
    timings = Dict{String, Any}()
    for transform_type in transform_types
        both = [grid .+ spectral for (grid, spectral) in zip(times[transform_type].to_grid, times[transform_type].to_spectral)]   # per timed run
        timings[String(transform_type)] = Dict(
            "graphs" => graph_counts(transforms[transform_type], layers),
            "times_to_grid_s" => times[transform_type].to_grid,
            "times_to_spectral_s" => times[transform_type].to_spectral,
            "to_grid_ms" => milliseconds(times[transform_type].to_grid),
            "to_spectral_ms" => milliseconds(times[transform_type].to_spectral),
            "both_ms" => milliseconds(both),
            "both_ms_fastest" => 1000 * minimum(reduce(vcat, both)),
            "both_ms_slowest" => 1000 * maximum(reduce(vcat, both)),
            "both_ms_per_round" => [1000 * median(round) for round in both],
        )
    end
    # how many times faster than the FFTs launched one by one, to the grid and back
    speedup = Dict(String(transform_type) => timings["fft"]["both_ms"] / timings[String(transform_type)]["both_ms"] for transform_type in transform_types)
    @info @sprintf(
        "%s: to grid + to spectral in ms (%d calls per timed run): %s; against cuFFT without graphs: %s", label, calls,
        join((@sprintf("%s %.3g + %.3g", transform_type, timings[String(transform_type)]["to_grid_ms"], timings[String(transform_type)]["to_spectral_ms"]) for transform_type in transform_types), ", "),
        join((@sprintf("%s %.3g", transform_type, speedup[String(transform_type)]) for transform_type in transform_types if transform_type != :fft), ", ")
    )
    return Dict(
        "layers" => layers, "calls" => calls, "orders" => orders, "transform_types" => timings,
        "speedup_over_fft" => speedup, "check" => Dict("reference" => String(REFERENCE_TRANSFORM_TYPE), check...),
    )
end

function run_truncation(truncation::Integer, nlayers::Integer, results_path::AbstractString)
    started = now()
    spectral_grid = SpectralGrid(; truncation, nlayers, architecture = SpeedyWeather.GPU())
    cpu_grid = SpectralGrid(; truncation, nlayers, architecture = SpeedyWeather.CPU())
    # the matrix transform only where its matrices fit on the device next to the other transforms
    matrix_bytes = matrix_transform_bytes(spectral_grid)
    device_bytes = CUDA.totalmem(CUDA.device())
    with_matrix = matrix_bytes <= MATRIX_MEMORY_SHARE * device_bytes
    @info "T$(truncation): building the transforms" nlat = spectral_grid.nlat matrix_transform_GB = matrix_bytes / 1.0e9 with_matrix
    transforms = Dict{Symbol, Any}(transform_type => build_transform(transform_type, spectral_grid) for transform_type in TRANSFORM_TYPES if transform_type != :matrix || with_matrix)
    cpu_transform = SpectralTransform(cpu_grid)

    # the transform types are what they are meant to be
    isnothing(transforms[:fft].dft_bands) && !transforms[:fft].gpu_graphs || error("The transform type fft is not FFTs without graphs.")
    isnothing(transforms[:fft_graphs].dft_bands) && transforms[:fft_graphs].gpu_graphs || error("The transform type fft_graphs is not FFTs with graphs.")
    isnothing(transforms[:dft].dft_bands) && error("The transform type dft has no bands of rings.")
    with_matrix && !(transforms[:matrix] isa MatrixSpectralTransform) && error("The transform type matrix is not the MatrixSpectralTransform.")

    # all tendencies of the PrimitiveWetModel at once, and one variable
    layers = (9nlayers + 1, nlayers)
    batches = Dict(string(K) => run_layers(transforms, cpu_transform, K, "T$(truncation), $K layers") for K in layers)

    result = Dict(
        "experiment" => "Spectral transforms on the GPU, see SpeedyWeather/verification/fourier/run_fourier.jl",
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
            "repeats" => ARGUMENTS["repeats"], "rounds" => ARGUMENTS["rounds"], "target_seconds" => TARGET_SECONDS,
            "matrix_memory_share" => MATRIX_MEMORY_SHARE,
        ),
        "NF" => string(spectral_grid.NF),
        "grid" => string(nameof(typeof(spectral_grid.grid))),
        "truncation" => truncation,
        "nlayers" => nlayers,
        "nlat" => spectral_grid.nlat,
        "transform_types" => Dict(
            String(transform_type) => haskey(transforms, transform_type) ?
                Dict("description" => TRANSFORM_TYPE_DESCRIPTIONS[transform_type], "run" => true, "transform" => transform_options(transforms[transform_type])) :
                Dict("description" => TRANSFORM_TYPE_DESCRIPTIONS[transform_type], "run" => false)
                for transform_type in TRANSFORM_TYPES
        ),
        # of the two matrices of the MatrixSpectralTransform, and of the device: the transform type matrix is run where
        # the former is at most `matrix_memory_share` of the latter
        "matrix_transform_bytes" => matrix_bytes,
        "device_bytes" => device_bytes,
        "layers" => collect(layers),
        "batches" => batches,
    )
    write_json(results_path, result)
    @info "Wrote $results_path"
    return nothing
end

"""Free the device memory of a finished truncation: its transforms are out of scope, the cached CUDA graphs
hold on to them though, as in the benchmarks' `free_memory!`."""
function free_memory!()
    SpeedyWeather.SpeedyTransforms.clear_fourier_graph_cache!(SpeedyWeather.GPU())
    GC.gc()
    CUDA.reclaim()
    return nothing
end

function main()
    truncations = parse.(Int, split(ARGUMENTS["truncations"], ","))
    nlayers = ARGUMENTS["nlayers"]
    results_dir = ARGUMENTS["results-dir"]
    mkpath(results_dir)
    @info "Spectral transforms on $(cuda_device()), Julia $(VERSION) with $(Threads.nthreads()) thread(s)" truncations nlayers ARGUMENTS
    flush_timer = Timer(_ -> (flush(stdout); flush(stderr)), 60; interval = 60)     # logs of SLURM jobs are buffered
    for truncation in truncations
        results_path = joinpath(results_dir, "T$(truncation)L$(nlayers).json")
        if isfile(results_path) && !ARGUMENTS["overwrite"]
            @info "Skipping T$(truncation), $results_path exists"
            continue
        end
        run_truncation(truncation, nlayers, results_path)
        free_memory!()
        flush(stdout); flush(stderr)
    end
    close(flush_timer)
    return nothing
end

main()
