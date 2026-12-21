#=
Tables and figure of the transform batching results of `run_batching.jl`: SYPD of the batched and the
split transforms and the speedup from batching against truncation, plus the correctness check, with FFTs and
with the truncated DFT in bands (`run_batching.jl --dft`) in one figure.

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/batching/report_batching.jl

Reads `<results-dir>/T*L*.json` and `<results-dir>/dft/T*L*.json` (default `batching/results/`, where
`run_batching.jl` writes them without and with `--dft`; either may be missing) and writes
`batching_summary.md`, `batching.csv` and `batching.{png,pdf}` into `--figures-dir` (default `batching/figures/`).
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "Table and figure of the transform batching results, see the comment at the top of report_batching.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "--results-dir"
    help = "directory with the results files of run_batching.jl, those with --dft in its subdirectory dft"
    default = joinpath(@__DIR__, "results")
    "--figures-dir"
    help = "directory for the table and the figure"
    default = joinpath(@__DIR__, "figures")
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

using CairoMakie
using Printf, Statistics
import JSON3

# The figure is formatted as the PrimitiveWet figures of the benchmarks page of the documentation (the row
# figure, `write_overview_row_figure`), whose helpers are reused: legend entries, resolution labels in degrees,
# the name of the architecture. Loads SpeedyWeather.
include(joinpath(@__DIR__, "..", "..", "..", "docs", "benchmark_figures.jl"))

const ARMS = ("batched", "split")
# line styles of the arms, as `TRANSFORM_STYLES` of benchmark_figures.jl: batched as LT+FT there, split
# in a style that is not that of the matrix transform (dashed diamonds)
const ARM_STYLES = Dict(
    "batched" => (short = "batched (default)", marker = :circle, linestyle = :solid),
    "split" => (short = "one transform per variable", marker = :rect, linestyle = :dot),
)

# The Fourier transforms in colours of the palette of the benchmarks page (`Makie.wong_colors()`, by index),
# those of `verification/fourier/report_fourier.jl`: the truncated DFT green, cuFFT blue
const FOURIER_TYPES = ("dft", "fft")
const FOURIER_COLORS = Dict("dft" => 3, "fft" => 1)
fourier_color(fourier_type) = Makie.wong_colors()[FOURIER_COLORS[fourier_type]]

# the Fourier transform of both arms of a result: FFTs, or with `run_batching.jl --dft` the truncated DFT in
# bands (results from before that option are with FFTs)
fourier(result) = get(result["settings"], "fourier", "fft")

"""Name of the Fourier transform of the results `results` (of one Fourier transform) in the legend."""
function fourier_name(results)
    fourier(first(results)) == "dft" && return "truncated DFT in bands (default)"
    graphs = unique(get(result["arms"]["batched"]["transform"], "gpu_graphs", true) for result in results)
    return graphs == [true] ? "cuFFT with graphs" : graphs == [false] ? "cuFFT without graphs" : "cuFFT"
end

"""The results files `T*L*.json` in `directory`, sorted by number of layers and truncation; none if the
directory does not exist."""
function read_results_files(directory)
    isdir(directory) || return Dict{String, Any}[]
    files = filter(file -> occursin(r"^T\d+L\d+\.json$", file), readdir(directory))
    results = [JSON3.read(read(joinpath(directory, file), String), Dict{String, Any}) for file in files]
    return sort!(results, by = result -> (result["nlayers"], result["truncation"]))
end

"""The results of `results_dir` (FFTs) and of its subdirectory `dft` (the truncated DFT), as Fourier
transform => results, only those with results."""
function read_results(results_dir)
    groups = Dict("fft" => read_results_files(results_dir), "dft" => read_results_files(joinpath(results_dir, "dft")))
    for (fourier_type, results) in groups
        all(==(fourier_type) ∘ fourier, results) ||
            error("The results of $fourier_type in $results_dir are not all with $fourier_type.")
    end
    filter!(group -> !isempty(last(group)), groups)
    isempty(groups) && error("No results files T*L*.json in $results_dir or $(joinpath(results_dir, "dft")).")
    allequal(result["nlayers"] for results in values(groups) for result in results) ||
        error("The results have different numbers of layers.")
    return groups
end

markdown_row(cells) = "| " * join(cells, " | ") * " |"
markdown_table(header, rows) = join([markdown_row(header), markdown_row(fill("---", length(header))), markdown_row.(rows)...], "\n")
format_sypd(s) = s < 10 ? @sprintf("%.1f", s) : @sprintf("%.0f", s)
spread(arm) = 100 * (arm["SYPD"] / arm["SYPD_slowest"] - arm["SYPD"] / arm["SYPD_fastest"])  # (slowest - fastest) / median time
# largest relative l2 difference over the prognostic variables, `comparison` "split_vs_batched" or "cpu_vs_batched"
largest_difference(result, comparison) = maximum(d["relative_l2"] for d in values(result["check"][comparison]))
bitwise(result, comparison) = all(d["bitwise_identical"] for d in values(result["check"][comparison]))
format_difference(result, comparison) = bitwise(result, comparison) ? "bitwise" : @sprintf("%.1e", largest_difference(result, comparison))
most_graphs(arm) = maximum((max(counts["forward"], counts["inverse"]) for counts in values(arm["graphs"])); init = 0)

function summary_table(results)
    header = [
        "T", "L", "Rings", "Δt [s]", "Steps", "SYPD batched", "SYPD split", "Speedup", "Speedup per round",
        "Check: split vs batched", "Check: CPU vs batched", "Batch sizes planned (batched)", "Most graphs per size (batched / split)",
        "Batch sizes chunked (split)",
    ]
    rows = map(results) do result
        batched, split = result["arms"]["batched"], result["arms"]["split"]
        [
            string(result["truncation"]), string(result["nlayers"]), string(result["nlat"]), @sprintf("%.0f", result["dt_s"]),
            string(result["steps"]),
            @sprintf("%s (±%.0f%%)", format_sypd(batched["SYPD"]), spread(batched) / 2),
            @sprintf("%s (±%.0f%%)", format_sypd(split["SYPD"]), spread(split) / 2),
            @sprintf("%.2f", result["speedup"]),
            join((@sprintf("%.2f", s) for s in result["speedup_per_round"]), ", "),
            format_difference(result, "split_vs_batched"),
            format_difference(result, "cpu_vs_batched"),
            join(batched["planned_batches"], ", "),
            "$(most_graphs(batched)) / $(most_graphs(split))",
            join(get(split, "chunked_batches", Int[]), ", "),
        ]
    end
    return markdown_table(header, rows)
end

function write_csv(path, groups)
    open(path, "w") do io
        println(io, "fourier,truncation,nlayers,nlat,dt_s,steps,sypd_batched,sypd_batched_slowest,sypd_batched_fastest,sypd_split,sypd_split_slowest,sypd_split_fastest,speedup,check_split_vs_batched,check_cpu_vs_batched")
        for fourier_type in FOURIER_TYPES, result in get(groups, fourier_type, [])
            batched, split = result["arms"]["batched"], result["arms"]["split"]
            values = (
                fourier_type, result["truncation"], result["nlayers"], result["nlat"], result["dt_s"], result["steps"],
                batched["SYPD"], batched["SYPD_slowest"], batched["SYPD_fastest"],
                split["SYPD"], split["SYPD_slowest"], split["SYPD_fastest"],
                result["speedup"], largest_difference(result, "split_vs_batched"), largest_difference(result, "cpu_vs_batched"),
            )
            println(io, join(values, ","))
        end
    end
    return path
end

"""Two panels in a row as the PrimitiveWet row figure of the benchmarks page (`write_overview_row_figure`
in docs/benchmark_figures.jl), sharing the truncation axis: SYPD of both arms against truncation, and the
speedup from batching, with every Fourier transform of `groups` (Fourier transform => results) in its colour.
The fastest point of every truncation is labelled with the resolution in degrees."""
function batching_figure(groups; size = (1000, 460))
    fourier_types = [fourier_type for fourier_type in FOURIER_TYPES if haskey(groups, fourier_type)]
    nlayers = first(first(values(groups)))["nlayers"]
    figure = Figure(; size, figure_padding = (4, 12, 4, 4))

    axis_sypd = Axis(figure[1, 1]; title = "$nlayers layers", ylabel = "SYPD (simulated years per wallclock day)", yscale = log10)
    fastest = Dict{Int, Tuple{Float64, Int}}()        # truncation => (largest SYPD, nlat)
    for fourier_type in fourier_types, arm in ARMS
        results = groups[fourier_type]
        style = ARM_STYLES[arm]
        truncations = [result["truncation"] for result in results]
        sypd = [result["arms"][arm]["SYPD"] for result in results]
        scatterlines!(
            axis_sypd, truncations, sypd; color = fourier_color(fourier_type), marker = style.marker,
            linestyle = style.linestyle, linewidth = 2, markersize = 10,
        )
        for (result, s) in zip(results, sypd)
            s > first(get(fastest, result["truncation"], (0.0, 0))) && (fastest[result["truncation"]] = (s, result["nlat"]))
        end
    end
    for (truncation, (sypd, nlat)) in fastest
        text!(
            axis_sypd, truncation, sypd; text = format_degrees(resolution_degrees(nlat)),
            align = (:left, :bottom), offset = (4, 4), fontsize = 10, color = (:black, 0.6),
        )
    end
    ylims!(axis_sypd, nothing, 2.5 * maximum(first, values(fastest)))     # fit the resolution labels, as on the benchmarks page

    axis_speedup = Axis(figure[1, 2]; title = "Speedup from batching", ylabel = "split time / batched time", yticks = 0:10)
    largest = 1.0
    for fourier_type in fourier_types
        results = groups[fourier_type]
        truncations = [result["truncation"] for result in results]
        speedups = [result["speedup"] for result in results]
        scatterlines!(axis_speedup, truncations, speedups; color = fourier_color(fourier_type), marker = :circle, linewidth = 2, markersize = 10)
        # label only the first, the largest and the last speedup (the low truncations are too close together
        # for all), below the line where it rises towards the next point, above it otherwise
        for i in unique([1, argmax(speedups), length(speedups)])
            rising = i < length(speedups) && speedups[i + 1] > speedups[i]
            text!(
                axis_speedup, truncations[i], speedups[i]; text = @sprintf("%.2f", speedups[i]),
                align = (:left, rising ? :top : :bottom), offset = (4, rising ? -4 : 4), fontsize = 10, color = (:black, 0.6),
            )
        end
        largest = max(largest, maximum(speedups))
    end
    ylims!(axis_speedup, 0, 1.2 * largest)

    linkxaxes!(axis_sypd, axis_speedup)
    xlims!(axis_sypd, nothing, 1.1 * maximum(keys(fastest)))
    Label(figure[2, 1:2], "Spectral truncation T")
    rowgap!(figure.layout, 1, 4)
    Legend(
        figure[3, 1:2],
        [
            [LineElement(; color = fourier_color(fourier_type), linewidth = 3) for fourier_type in fourier_types],
            [legend_element(:gray30, ARM_STYLES[arm]) for arm in ARMS],
        ],
        [[fourier_name(groups[fourier_type]) for fourier_type in fourier_types], [ARM_STYLES[arm].short for arm in ARMS]],
        ["Fourier transform ($(ARCHITECTURE_NAMES["gpu-nvidia"]))", "Transforms (LT+FT)"];
        orientation = :horizontal, titleposition = :left, framevisible = false, nbanks = 2,
        patchsize = (40, 12), padding = (0, 0, 0, 0),
    )
    rowgap!(figure.layout, 2, 6)
    return figure
end

function main()
    groups = read_results(ARGUMENTS["results-dir"])
    figures_dir = mkpath(ARGUMENTS["figures-dir"])
    all_results = [result for results in values(groups) for result in results]
    first_result = first(all_results)
    settings = first_result["settings"]
    packages = first_result["packages"]
    versions = join(("$key $(packages[key])" for key in ("SpeedyWeather", "SpeedyTransforms", "CUDA") if haskey(packages, key)), ", ")
    commits = unique(result["git"]["commit"] for result in all_results)
    devices = unique(result["device"] for result in all_results)

    summary = """
    # Transform batching on the GPU

    PrimitiveWetModel, Float32, $(first_result["grid"]), `SpectralTransform` with the Legendre transform and,
    as its Fourier transform, FFTs (`dft_bands = 0`) or the truncated DFT in bands (the default on the GPU,
    `run_batching.jl --dft`). Batched: the GPU default `transform_batch`, every transform call is one batched
    transform. Split: one transform per variable (chunks of $(first_result["nlayers"]) layers and single layers).
    Speedup = median time split / median time batched over all timed runs ($(settings["repeats"]) per arm and
    round, $(settings["rounds"]) rounds with alternating order, runs $(settings["length"])× the steps of the
    benchmarks). ± is half the spread (slowest - fastest) of the timed runs. Check: largest relative l2
    difference over the prognostic variables to the batched arm after $(first_result["check"]["steps"]) steps
    from the same initial state, of the split arm and, as yardstick, of the CPU model.

    Device(s): $(join(devices, "; ")). Julia $(first_result["julia"]); $versions. Commit(s): $(join(commits, ", ")).
    """
    for fourier_type in FOURIER_TYPES
        haskey(groups, fourier_type) || continue
        summary *= "\n## $(fourier_name(groups[fourier_type]))\n\n" * summary_table(groups[fourier_type]) * "\n"
    end
    write(joinpath(figures_dir, "batching_summary.md"), summary)
    write_csv(joinpath(figures_dir, "batching.csv"), groups)
    figure = batching_figure(groups)
    for extension in ("png", "pdf")
        save(joinpath(figures_dir, "batching.$extension"), figure; px_per_unit = 2)
    end
    println(summary)
    println("Wrote $(joinpath(figures_dir, "batching_summary.md")), batching.csv, batching.png and batching.pdf")
    return nothing
end

main()
