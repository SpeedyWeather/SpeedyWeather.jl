#=
Table and figure of the transform batching results of `run_batching.jl`: SYPD of the batched and the
split transforms and the speedup from batching against truncation, plus the correctness check.

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/batching/report_batching.jl

Reads `<results-dir>/T*L*.json` (default `batching/results/`) and writes `batching_summary.md`,
`batching.csv` and `batching.{png,pdf}` into `--figures-dir` (default `batching/figures/`).
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "Table and figure of the transform batching results, see the comment at the top of report_batching.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "--results-dir"
    help = "directory with the results files of run_batching.jl"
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
# figure, `write_overview_row_figure`), whose helpers are reused: colour of the architecture (the Nvidia
# GPU's colour there), legend entries, resolution labels in degrees. Loads SpeedyWeather.
include(joinpath(@__DIR__, "..", "..", "..", "docs", "benchmark_figures.jl"))

const ARMS = ("batched", "split")
# line styles of the arms, as `TRANSFORM_STYLES` of benchmark_figures.jl: batched as LT+FT there, split
# in a style that is not that of the matrix transform (dashed diamonds)
const ARM_STYLES = Dict(
    "batched" => (short = "batched (default)", marker = :circle, linestyle = :solid),
    "split" => (short = "one transform per variable", marker = :rect, linestyle = :dot),
)

"""Colour of the Nvidia GPU in the figures of the benchmarks page: by its position among the
architectures of the benchmark results (`architecture_color`, `sorted_arch_labels`)."""
function nvidia_color()
    labels = sorted_arch_labels(load_results())
    index = something(findfirst(==("gpu-nvidia"), labels), findfirst(==("gpu-nvidia"), ARCH_ORDER))
    # `architecture_color` takes the label too where the architectures have fixed colours
    return applicable(architecture_color, "gpu-nvidia", index) ? architecture_color("gpu-nvidia", index) : architecture_color(index)
end

function read_results(results_dir)
    files = filter(file -> occursin(r"^T\d+L\d+\.json$", file), readdir(results_dir))
    isempty(files) && error("No results files T*L*.json in $results_dir.")
    results = [JSON3.read(read(joinpath(results_dir, file), String), Dict{String, Any}) for file in files]
    return sort!(results, by = result -> (result["nlayers"], result["truncation"]))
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

# the Fourier transform of both arms: FFTs, or with `run_batching.jl --dft` the truncated DFT in bands (results
# from before that option are with FFTs)
fourier(result) = get(result["settings"], "fourier", "fft")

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

function write_csv(path, results)
    open(path, "w") do io
        println(io, "truncation,nlayers,nlat,dt_s,steps,sypd_batched,sypd_batched_slowest,sypd_batched_fastest,sypd_split,sypd_split_slowest,sypd_split_fastest,speedup,check_split_vs_batched,check_cpu_vs_batched")
        for result in results
            batched, split = result["arms"]["batched"], result["arms"]["split"]
            values = (
                result["truncation"], result["nlayers"], result["nlat"], result["dt_s"], result["steps"],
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
in docs/benchmark_figures.jl), sharing the truncation axis: SYPD of both arms against truncation, the
points of the batched arm labelled with their resolution in degrees, and the speedup from batching."""
function batching_figure(results; size = (1000, 460))
    truncations = [result["truncation"] for result in results]
    nlayers = only(unique(result["nlayers"] for result in results))
    color = nvidia_color()
    figure = Figure(; size, figure_padding = (4, 12, 4, 4))

    axis_sypd = Axis(figure[1, 1]; title = "$nlayers layers", ylabel = "SYPD (simulated years per wallclock day)", yscale = log10)
    for arm in ARMS
        style = ARM_STYLES[arm]
        sypd = [result["arms"][arm]["SYPD"] for result in results]
        scatterlines!(axis_sypd, truncations, sypd; color, marker = style.marker, linestyle = style.linestyle, linewidth = 2, markersize = 10)
    end
    batched = [result["arms"]["batched"]["SYPD"] for result in results]
    for (result, sypd) in zip(results, batched)
        text!(
            axis_sypd, result["truncation"], sypd; text = format_degrees(resolution_degrees(result["nlat"])),
            align = (:left, :bottom), offset = (4, 4), fontsize = 10, color = (:black, 0.6),
        )
    end
    ylims!(axis_sypd, nothing, 2.5 * maximum(batched))     # fit the resolution labels, as on the benchmarks page

    speedups = [result["speedup"] for result in results]
    axis_speedup = Axis(figure[1, 2]; title = "Speedup from batching", ylabel = "split time / batched time", yticks = 0:10)
    scatterlines!(axis_speedup, truncations, speedups; color, marker = :circle, linewidth = 2, markersize = 10)
    # label only the first, the largest and the last speedup (the low truncations are too close together for
    # all), below the line where it rises towards the next point, above it otherwise
    for i in unique([1, argmax(speedups), length(speedups)])
        rising = i < length(speedups) && speedups[i + 1] > speedups[i]
        text!(
            axis_speedup, truncations[i], speedups[i]; text = @sprintf("%.2f", speedups[i]),
            align = (:left, rising ? :top : :bottom), offset = (4, rising ? -4 : 4), fontsize = 10, color = (:black, 0.6),
        )
    end
    ylims!(axis_speedup, 0, 1.2 * maximum(speedups))

    linkxaxes!(axis_sypd, axis_speedup)
    xlims!(axis_sypd, nothing, 1.1 * maximum(truncations))
    Label(figure[2, 1:2], "Spectral truncation T")
    rowgap!(figure.layout, 1, 4)
    Legend(
        figure[3, 1:2],
        [[LineElement(; color, linewidth = 3)], [legend_element(:gray30, ARM_STYLES[arm]) for arm in ARMS]],
        [[ARCHITECTURE_NAMES["gpu-nvidia"]], [ARM_STYLES[arm].short for arm in ARMS]],
        ["Architecture", "Transforms (LT+FT)"];
        orientation = :horizontal, titleposition = :left, framevisible = false, nbanks = 2,
        patchsize = (40, 12), padding = (0, 0, 0, 0),
    )
    rowgap!(figure.layout, 2, 6)
    return figure
end

function main()
    results = read_results(ARGUMENTS["results-dir"])
    figures_dir = mkpath(ARGUMENTS["figures-dir"])
    first_result = first(results)
    settings = first_result["settings"]
    packages = first_result["packages"]
    versions = join(("$key $(packages[key])" for key in ("SpeedyWeather", "SpeedyTransforms", "CUDA") if haskey(packages, key)), ", ")
    commits = unique(result["git"]["commit"] for result in results)
    allequal(fourier.(results)) || error("The results in $(ARGUMENTS["results-dir"]) are with different Fourier transforms.")

    summary = """
    # Transform batching on the GPU

    PrimitiveWetModel, Float32, $(first_result["grid"]), `SpectralTransform` with the Legendre transform and
    $(fourier(first_result) == "dft" ? "the truncated DFT in bands (the default on the GPU)" : "FFTs (`dft_bands = 0`)") at every truncation.
    Batched: the GPU default `transform_batch`, every transform call is one batched transform. Split: one
    transform per variable (chunks of $(first_result["nlayers"]) layers and single layers). Speedup = median time
    split / median time batched over all timed runs ($(settings["repeats"]) per arm and round, $(settings["rounds"])
    rounds with alternating order, runs $(settings["length"])× the steps of the benchmarks). ± is half the spread
    (slowest - fastest) of the timed runs. Check: largest relative l2 difference over the prognostic variables
    to the batched arm after $(first_result["check"]["steps"]) steps from the same initial state, of the split
    arm and, as yardstick, of the CPU model.

    Device: $(first_result["device"]). Julia $(first_result["julia"]); $versions. Commit(s): $(join(commits, ", ")).

    $(summary_table(results))
    """
    write(joinpath(figures_dir, "batching_summary.md"), summary)
    write_csv(joinpath(figures_dir, "batching.csv"), results)
    figure = batching_figure(results)
    for extension in ("png", "pdf")
        save(joinpath(figures_dir, "batching.$extension"), figure; px_per_unit = 2)
    end
    println(summary)
    println("Wrote $(joinpath(figures_dir, "batching_summary.md")), batching.csv, batching.png and batching.pdf")
    return nothing
end

main()
