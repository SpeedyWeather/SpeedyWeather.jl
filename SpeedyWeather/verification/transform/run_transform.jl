#=
Round-trip errors of the spectral transform of one variant (architecture + spectral transform, see
`variants.jl`) at several truncations and batch sizes, and its one-way differences to the CPU
reference (the variant `cpu` of `variants.jl`, computed in the same process). One variant per process:
only the backend packages of the chosen variant are loaded. Writes `<results-dir>/transform/<name>.json`
(see `transform_common.jl`), rewritten after every truncation and batch size.

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/transform/run_transform.jl cpu
    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/transform/run_transform.jl cuda
    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/transform/run_transform.jl reactant-gpu \
        --truncations 1024 --name reactant-gpu_T1024

For every truncation T, batch size K and seed, in Float32 on the octahedral Gaussian grid (the
default grid) of `SpectralGrid(; truncation = T, nlayers, dealiasing)`:

    CPU reference (S₀, variant `cpu`)       variant (S, its architecture, same input)
    c  = S₀⁻¹(S₀(randn))   the input         g₁ = S(c)       one way to grid:     g₁ vs g₀
    g₀ = S₀(c)                               c₂ = S⁻¹(g₁)    round trip spectral: c₂ vs c
    c₀ = S₀⁻¹(g₀)                            g₂ = S(c₂)      round trip grid:     g₂ vs g₁
    g₀₂ = S₀(c₀)                             c₁ = S⁻¹(g₀)    one way to spectral: c₁ vs c₀
    CPU in Float64 (S₆₄, same grid):         error to grid:      g₁ vs S₆₄(c),  CPU: g₀ vs S₆₄(c)
                                             error to spectral:  c₁ vs S₆₄⁻¹(g₀), CPU: c₀ vs S₆₄⁻¹(g₀)

The CPU reference's own round trip (c₀ vs c, g₀₂ vs g₀) is the yardstick of the round trips and
one-way differences, its error against Float64 that of the variant's errors against Float64. With
dealiasing 3 (the default here) the transform on this grid is exact in Float64 (a round trip to about
1e-14), so S₆₄ is the exact transform of the Float32 input to well below Float32 rounding; with the
model's default dealiasing 2 it is not exact at the highest degrees from about T86 on. The variant's
transforms run on fixed device buffers (as in the model) through `transform_functions`, compiled on
Reactant (`backends/reactant.jl`). `run_transform.jl --help` lists the options.
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "Spectral transform round trips of one variant, see the comment at the top of run_transform.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "variant"
    help = "a variant of variants.jl, e.g. cpu, cuda, reactant-gpu"
    required = true
    "--truncations"
    help = "comma-separated spectral truncations (1-based)"
    default = "32,43,64,86,128,171,256,342,512,1024"
    "--batches"
    help = "comma-separated batch sizes K (number of fields transformed at once), at most 9 nlayers + 1"
    default = "1,73"
    "--seeds"
    help = "comma-separated seeds of the random input"
    default = "1,2,3"
    "--dealiasing"
    help = "dealiasing of the SpectralGrid (the model's default is 2; with 3 the transform is exact in Float64, see the comment at the top)"
    arg_type = Float64
    default = 3.0
    "--nlayers"
    help = "nlayers of the SpectralGrid: sets the batch sizes the transform pre-plans and its scratch memory (9 nlayers + 1 fields)"
    arg_type = Int
    default = 8
    "--reference"
    help = "the variant of variants.jl computed in every process as the reference, must need no backend packages"
    default = "cpu"
    "--name"
    help = "name of the results file, default: the variant name"
    default = ""
    "--results-dir"
    help = "directory for the results files"
    default = joinpath(@__DIR__, "results")
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)
parse_list(string) = parse.(Int, split(string, ','; keepempty = false))

include(joinpath(@__DIR__, "..", "variants.jl"))     # the registry, shared with the other verification tests
for name in (ARGUMENTS["variant"], ARGUMENTS["reference"])
    haskey(VARIANTS, name) || error("Unknown variant $name, variants.jl has: $(join(sort(collect(keys(VARIANTS))), ", ")).")
end
const VARIANT_NAME = ARGUMENTS["variant"]
const VARIANT = VARIANTS[VARIANT_NAME]
const REFERENCE_NAME = ARGUMENTS["reference"]
const REFERENCE = VARIANTS[REFERENCE_NAME]
isempty(REFERENCE.packages) || error("The reference variant $REFERENCE_NAME needs packages $(REFERENCE.packages), it has to run in every process.")

# flush the logs regularly, stdout redirected to a file is buffered (e.g. during long compilations)
const FLUSH_TIMER = Timer(_ -> (flush(stdout); flush(stderr)), 30; interval = 30)

# backend packages BEFORE SpeedyWeather, so that its extensions register the device array types
for package in VARIANT.packages
    @eval using $package
end
using SpeedyWeather, Dates, Printf
include(joinpath(VERIFICATION_DIRECTORY, "common.jl"))
include("transform_common.jl")
VARIANT.setup()
foreach(file -> include(joinpath(VERIFICATION_DIRECTORY, file)), VARIANT.include)

report(message) = (println(Dates.format(now(), "HH:MM:SS"), " ", message); flush(stdout))

"""CRC32c of the verification scripts this run included (they may be uncommitted), by their path relative
to the verification directory."""
function script_checksums()
    paths = [
        joinpath(@__DIR__, "run_transform.jl"), joinpath(@__DIR__, "transform_common.jl"),
        joinpath(VERIFICATION_DIRECTORY, "common.jl"), joinpath(VERIFICATION_DIRECTORY, "variants.jl"),
        (joinpath(VERIFICATION_DIRECTORY, file) for file in VARIANT.include)...,
    ]
    return Dict(relpath(path, VERIFICATION_DIRECTORY) => checksum(read(path)) for path in paths)
end

"""Copy the host array `source` into the device buffer `destination` (the `.data` of a field or of
coefficients) and check that it arrived unchanged."""
function copy_to_device!(destination, source)
    copyto!(destination.data, source.data)
    Array(destination.data) == source.data || error("Copying to the device changed the data.")
    return destination
end

"""The round trips of one seed: CPU reference and variant, see the comment at the top. Returns the
diagnostics of the variant and of the reference, and checksums of the input and the reference."""
function measure_seed!(buffers, functions, S, reference, setup, K, seed)
    (; S₀, spectral_grid₀, S₆₄, spectral_grid₆₄) = reference

    # CPU REFERENCE
    c = transform_input(spectral_grid₀, S₀, K, seed)
    g₀ = transform(c, S₀)
    c₀ = transform(g₀, S₀)
    g₀₂ = transform(c₀, S₀)

    # CPU IN FLOAT64 of the same inputs (c for spectral → grid, g₀ for grid → spectral)
    c₆₄ = zeros(ComplexF64, spectral_grid₆₄.spectrum, K)
    c₆₄.data .= c.data
    g₀₆₄ = zeros(Float64, spectral_grid₆₄.grid, K)
    g₀₆₄.data .= g₀.data
    gₓ = transform(c₆₄, S₆₄)          # the exact grid of the input c
    cₓ = transform(g₀₆₄, S₆₄)         # the exact coefficients of the input g₀

    # VARIANT on fixed buffers
    (; coeffs_in, field_in, field_1, coeffs_2, field_2, coeffs_1) = buffers
    (; to_grid!, to_spectral!) = functions
    copy_to_device!(coeffs_in, c)
    copy_to_device!(field_in, g₀)
    to_grid!(field_1, coeffs_in, S)
    to_spectral!(coeffs_2, field_1, S)
    to_grid!(field_2, coeffs_2, S)
    to_spectral!(coeffs_1, field_in, S)
    g₁, c₂, g₂, c₁ = Array(field_1.data), Array(coeffs_2.data), Array(field_2.data), Array(coeffs_1.data)
    # the inputs must be unchanged (no transform writes into its input)
    Array(coeffs_in.data) == c.data && Array(field_in.data) == g₀.data || error("A transform changed its input.")

    variant = Dict(
        "roundtrip_grid" => relative_differences(g₂, g₁, setup.grid),
        "roundtrip_spectral" => relative_differences(c₂, c.data, setup.spectral),
        "oneway_to_grid" => relative_differences(g₁, g₀.data, setup.grid),
        "oneway_to_spectral" => relative_differences(c₁, c₀.data, setup.spectral),
        "float64_to_grid" => relative_differences(g₁, gₓ.data, setup.grid),
        "float64_to_spectral" => relative_differences(c₁, cₓ.data, setup.spectral),
    )
    reference_errors = Dict(
        "roundtrip_grid" => relative_differences(g₀₂.data, g₀.data, setup.grid),
        "roundtrip_spectral" => relative_differences(c₀.data, c.data, setup.spectral),
        "float64_to_grid" => relative_differences(g₀.data, gₓ.data, setup.grid),
        "float64_to_spectral" => relative_differences(c₀.data, cₓ.data, setup.spectral),
    )
    checksums = Dict(
        "input" => checksum(c.data), "reference_grid" => checksum(g₀.data), "reference_spectral" => checksum(c₀.data),
        "float64_grid" => checksum(gₓ.data), "float64_spectral" => checksum(cₓ.data),
    )
    return variant, reference_errors, checksums
end

"""Largest value over the seeds of every scalar diagnostic (l2, max) of `per_seed` (a vector of
Dicts diagnostic => Dict(norm => value)); NaN if any seed is NaN."""
function max_over_seeds(per_seed)
    return Dict(
        diagnostic => Dict(
                norm => maximum(seed_errors[diagnostic][norm] for seed_errors in per_seed)
                    for norm in ("l2", "max")
            ) for diagnostic in keys(first(per_seed))
    )
end

scalars(errors) = Dict(diagnostic => Dict(norm => errors[diagnostic][norm] for norm in ("l2", "max")) for diagnostic in keys(errors))
breakdowns(errors) = Dict(diagnostic => errors[diagnostic]["breakdown"] for diagnostic in keys(errors))

"""One truncation and batch size: buffers on the variant's device, the transform functions (compiled
on Reactant), every seed. Returns the case's entry of the results file."""
function measure_case(spectral_grid, S, reference, setup, truncation, K, seeds)
    architecture = spectral_grid.architecture
    planned_before = planned_batches(S)
    buffers = (
        coeffs_in = zeros(ComplexF32, spectral_grid.spectrum, K), field_in = zeros(Float32, spectral_grid.grid, K),
        field_1 = zeros(Float32, spectral_grid.grid, K), coeffs_2 = zeros(ComplexF32, spectral_grid.spectrum, K),
        field_2 = zeros(Float32, spectral_grid.grid, K), coeffs_1 = zeros(ComplexF32, spectral_grid.spectrum, K),
    )
    functions = transform_functions(architecture, S, buffers.field_1, buffers.coeffs_in)

    per_seed_variant, per_seed_reference, per_seed_checksums, per_seed_time = [], [], [], Float64[]
    for seed in seeds
        local variant, reference_errors, checksums
        time = @elapsed begin
            variant, reference_errors, checksums = measure_seed!(buffers, functions, S, reference, setup, K, seed)
        end
        push!(per_seed_variant, variant)
        push!(per_seed_reference, reference_errors)
        push!(per_seed_checksums, checksums)
        push!(per_seed_time, time)
        report(
            @sprintf(
                "  K = %2d, seed %d: round trip grid %.2e (CPU %.2e), spectral %.2e (CPU %.2e); one way to grid %.2e, to spectral %.2e; vs Float64 to grid %.2e (CPU %.2e), to spectral %.2e (CPU %.2e) (l2) in %.1f s",
                K, seed, variant["roundtrip_grid"]["l2"], reference_errors["roundtrip_grid"]["l2"],
                variant["roundtrip_spectral"]["l2"], reference_errors["roundtrip_spectral"]["l2"],
                variant["oneway_to_grid"]["l2"], variant["oneway_to_spectral"]["l2"],
                variant["float64_to_grid"]["l2"], reference_errors["float64_to_grid"]["l2"],
                variant["float64_to_spectral"]["l2"], reference_errors["float64_to_spectral"]["l2"], time
            )
        )
    end
    return Dict(
        "status" => "complete",
        "truncation" => truncation, "batch" => K, "seeds" => collect(seeds),
        "planned_batches_before" => planned_before, "planned_batches_after" => planned_batches(S),
        "batch_planned_before" => isnothing(planned_before) ? nothing : K in planned_before,
        "max_over_seeds" => max_over_seeds(per_seed_variant),
        "reference_max_over_seeds" => max_over_seeds(per_seed_reference),
        "per_seed" => [
            Dict(
                    "seed" => seed, "errors" => scalars(variant), "reference_errors" => scalars(reference_errors),
                    "breakdown" => breakdowns(variant), "reference_breakdown" => breakdowns(reference_errors),
                    "checksums" => checksums, "time_s" => time,
                ) for (seed, variant, reference_errors, checksums, time) in
                zip(seeds, per_seed_variant, per_seed_reference, per_seed_checksums, per_seed_time)
        ],
        "compile_time_s" => functions.compile_time,
    )
end

function main(; truncations, batches, seeds, nlayers, dealiasing, name, results_dir)
    name = isempty(name) ? VARIANT_NAME : name
    directory = mkpath(results_dir)
    json_path = joinpath(directory, "$name.json")
    maximum(batches) <= 9nlayers + 1 || error("Batch sizes up to 9 nlayers + 1 = $(9nlayers + 1), got $(maximum(batches)).")
    device = VARIANT.device()
    report("transform round trips, variant $VARIANT_NAME ($(VARIANT.description)), reference $REFERENCE_NAME → $json_path")
    report("device: $device")

    meta = Dict{String, Any}(
        "kind" => TRANSFORM_KIND, "name" => name, "status" => "running",
        "variant" => VARIANT_NAME, "variant_description" => VARIANT.description,
        "reference" => REFERENCE_NAME, "reference_description" => REFERENCE.description,
        "diagnostics" => Dict(string(key) => value for (key, value) in pairs(DIAGNOSTICS)),
        "norms" => Dict(
            "l2" => "sqrt(Σ w|a-b|² / Σ w|b|²) over all points or harmonics and all K fields; w = solid angle on the grid, 1 (m = 0) or 2 (m > 0) per harmonic",
            "max" => "max|a-b| / max|b| over all points or harmonics and all K fields",
            "breakdown" => "per bin (ring 1 = northernmost; degree and order 0-based) difference = sqrt(Σ_bin w|a-b|²) and reference = sqrt(Σ_bin w|b|²), both divided by sqrt(Σ w|b|²)",
        ),
        "input" => "randn(Xoshiro(seed), ComplexF32, spectrum, K) on the CPU, then one round trip spectral → grid → spectral with the reference transform",
        "float64_reference" => "the reference variant's transform constructor on a Float64 SpectralGrid (CPU, same truncation, grid and dealiasing), applied to the Float32 inputs converted to Float64",
        "truncations" => truncations, "batches" => batches, "seeds" => seeds, "nlayers" => nlayers, "dealiasing" => dealiasing, "NF" => "Float32",
        "architecture" => string(typeof(VARIANT.architecture())), "device" => device,
        "software" => Dict(
            "julia" => string(VERSION), "packages" => package_versions(),
            "git" => git_info(pkgdir(SpeedyWeather)), "speedyweather_path" => pkgdir(SpeedyWeather),
        ),
        "environment" => Dict(
            "hostname" => gethostname(), "julia_threads" => Threads.nthreads(), "date" => string(now()),
            "slurm_job_id" => get(ENV, "SLURM_JOB_ID", ""),
            "XLA_FLAGS" => get(ENV, "XLA_FLAGS", ""), "NVIDIA_TF32_OVERRIDE" => get(ENV, "NVIDIA_TF32_OVERRIDE", ""),
            "XLA_REACTANT_GPU_MEM_FRACTION" => get(ENV, "XLA_REACTANT_GPU_MEM_FRACTION", ""),
            "XLA_REACTANT_GPU_PREALLOCATE" => get(ENV, "XLA_REACTANT_GPU_PREALLOCATE", ""),
        ),
        # the verification scripts are not necessarily committed: CRC32c of the files this run used
        "scripts" => script_checksums(),
        "truncation_settings" => Dict{String, Any}(),
        "cases" => Any[],
    )
    write_transform_results(json_path, meta)

    for truncation in truncations
        report("T$truncation")
        settings = Dict{String, Any}("status" => "running")
        meta["truncation_settings"][string(truncation)] = settings
        try
            setup_time = @elapsed begin
                spectral_grid₀ = SpectralGrid(; truncation, nlayers, dealiasing, architecture = REFERENCE.architecture())
                S₀ = REFERENCE.transform(spectral_grid₀)
                spectral_grid₆₄ = SpectralGrid(; NF = Float64, truncation, nlayers, dealiasing, architecture = REFERENCE.architecture())
                S₆₄ = REFERENCE.transform(spectral_grid₆₄)
                spectral_grid = SpectralGrid(; truncation, nlayers, dealiasing, architecture = VARIANT.architecture())
                S = VARIANT.transform(spectral_grid)
            end
            spectral_grid.NF == spectral_grid₀.NF == Float32 || error("Number format $(spectral_grid.NF), the transforms are verified in Float32.")
            spectral_grid₆₄.grid.nlat_half == spectral_grid₀.grid.nlat_half && spectral_grid₆₄.spectrum.lmax == spectral_grid₀.spectrum.lmax ||
                error("The Float64 reference's grid or spectrum differs from the reference's.")
            nameof(typeof(spectral_grid.grid)) == nameof(typeof(spectral_grid₀.grid)) &&
                spectral_grid.grid.nlat_half == spectral_grid₀.grid.nlat_half &&
                (spectral_grid.spectrum.lmax, spectral_grid.spectrum.mmax) == (spectral_grid₀.spectrum.lmax, spectral_grid₀.spectrum.mmax) ||
                error("The variant's grid or spectrum differs from the reference's.")
            grid = spectral_grid₀.grid
            merge!(
                settings, Dict(
                    "grid" => string(nameof(typeof(grid))), "nlat_half" => grid.nlat_half, "npoints" => RingGrids.get_npoints(grid),
                    "ring_latitudes" => RingGrids.get_latd(grid), "lmax" => spectral_grid.spectrum.lmax, "mmax" => spectral_grid.spectrum.mmax,
                    "dealiasing" => spectral_grid.dealiasing, "transform_batch" => spectral_grid.transform_batch,
                    "transform" => transform_options(S), "bands" => band_layout(S),
                    "reference_transform" => transform_options(S₀), "reference_bands" => band_layout(S₀),
                    "setup_time_s" => setup_time,
                )
            )
            report(@sprintf("  transform built in %.1f s: %s", setup_time, transform_options(S)))
            setup = norm_setup(spectral_grid₀)
            reference = (; S₀, spectral_grid₀, S₆₄, spectral_grid₆₄)
            for K in batches
                case = try
                    measure_case(spectral_grid, S, reference, setup, truncation, K, seeds)
                catch exception
                    message = sprint(showerror, exception)
                    report("  K = $K FAILED: $(first(message, 2000))")
                    Dict("status" => "failed", "truncation" => truncation, "batch" => K, "error" => first(message, 5000))
                end
                push!(meta["cases"], case)
                write_transform_results(json_path, meta)
            end
            settings["status"] = "complete"
        catch exception
            message = sprint(showerror, exception)
            report("T$truncation FAILED: $(first(message, 2000))")
            settings["status"] = "failed"
            settings["error"] = first(message, 5000)
        end
        write_transform_results(json_path, meta)
        GC.gc(true)
    end
    failed = count(case -> case["status"] != "complete", meta["cases"]) +
        count(settings -> settings["status"] != "complete", values(meta["truncation_settings"]))
    meta["status"] = failed == 0 ? "complete" : "complete with failures"
    write_transform_results(json_path, meta)
    report("$(meta["status"]): $json_path")
    return meta
end

main(;
    truncations = parse_list(ARGUMENTS["truncations"]), batches = parse_list(ARGUMENTS["batches"]),
    seeds = parse_list(ARGUMENTS["seeds"]), nlayers = ARGUMENTS["nlayers"], dealiasing = ARGUMENTS["dealiasing"], name = ARGUMENTS["name"],
    results_dir = ARGUMENTS["results-dir"],
)
close(FLUSH_TIMER)
