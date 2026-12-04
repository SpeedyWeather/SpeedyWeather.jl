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

# style as the figures of jw/compare_jw.jl
const SLOT_COLORS = ["#257de0", "#f47230"]      # categorical slots 1 and 2: batched, split
const INK, INK_SECONDARY, GRID_COLOR = "#191919", "#666666", "#e7e7e7"
const ARMS = ("batched", "split")
const ARM_LABELS = Dict("batched" => "batched transforms (default)", "split" => "one transform per variable")
const ARM_MARKERS = Dict("batched" => :circle, "split" => :rect)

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

function summary_table(results)
    header = [
        "T", "L", "Rings", "Δt [s]", "Steps", "SYPD batched", "SYPD split", "Speedup", "Speedup per round",
        "Check: split vs batched", "Check: CPU vs batched", "Batch sizes planned (batched)", "Most graphs per size (batched / split)",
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

function style_axis!(axis)
    axis.xgridcolor = GRID_COLOR
    axis.ygridcolor = GRID_COLOR
    axis.xlabelcolor = INK_SECONDARY
    axis.ylabelcolor = INK_SECONDARY
    axis.xticklabelcolor = INK_SECONDARY
    axis.yticklabelcolor = INK_SECONDARY
    axis.leftspinecolor = "#c2c2c2"
    axis.bottomspinecolor = "#c2c2c2"
    axis.topspinevisible = false
    axis.rightspinevisible = false
    return axis
end

"""Ticks at 1, 2, 5 times powers of 10 between `low` and `high`, labelled as plain numbers."""
function plain_log_ticks(low, high)
    values = [m * 10.0^k for k in floor(Int, log10(low)):ceil(Int, log10(high)) for m in (1, 2, 5)]
    values = filter(v -> low <= v <= high, values)
    return (values, [v >= 1 ? string(round(Int, v)) : string(v) for v in values])
end

"""Two panels against truncation (one layer count): SYPD of both arms with the range of the timed runs,
and the speedup from batching with the per-round values."""
function batching_figure(results)
    truncations = [result["truncation"] for result in results]
    nlayers = only(unique(result["nlayers"] for result in results))
    ticks = (truncations, string.(truncations))
    figure = Figure(size = (1000, 420), fontsize = 13)

    lowest = minimum(result["arms"][arm]["SYPD_slowest"] for result in results, arm in ARMS)
    highest = maximum(result["arms"][arm]["SYPD_fastest"] for result in results, arm in ARMS)
    axis_sypd = style_axis!(Axis(figure[1, 1]; xscale = log10, yscale = log10, xticks = ticks,
        yticks = plain_log_ticks(lowest / 1.5, highest * 1.5),
        xlabel = "Spectral truncation (L$nlayers)", ylabel = "Simulated years per day"))
    for (i, arm) in enumerate(ARMS)
        sypd = [result["arms"][arm]["SYPD"] for result in results]
        slowest = [result["arms"][arm]["SYPD_slowest"] for result in results]
        fastest = [result["arms"][arm]["SYPD_fastest"] for result in results]
        rangebars!(axis_sypd, truncations, slowest, fastest; color = SLOT_COLORS[i], whiskerwidth = 6, linewidth = 1.5)
        scatterlines!(axis_sypd, truncations, sypd; color = SLOT_COLORS[i], linewidth = 2, marker = ARM_MARKERS[arm],
            markersize = 9, strokecolor = :white, strokewidth = 1, label = ARM_LABELS[arm])
    end
    axislegend(axis_sypd; position = :rt, framevisible = false, labelcolor = INK_SECONDARY)

    axis_speedup = style_axis!(Axis(figure[1, 2]; xscale = log10, xticks = ticks,
        xlabel = "Spectral truncation (L$nlayers)", ylabel = "Speedup from batching (split / batched time)"))
    hlines!(axis_speedup, [1]; color = INK_SECONDARY, linewidth = 1, linestyle = :dash)
    for result in results, speedup in result["speedup_per_round"]
        scatter!(axis_speedup, [result["truncation"]], [speedup]; color = (SLOT_COLORS[1], 0.45), markersize = 6)
    end
    speedups = [result["speedup"] for result in results]
    scatterlines!(axis_speedup, truncations, speedups; color = SLOT_COLORS[1], linewidth = 2, markersize = 9,
        strokecolor = :white, strokewidth = 1)
    for (truncation, speedup) in zip(truncations, speedups)
        text!(axis_speedup, truncation, speedup; text = @sprintf("%.2f", speedup), align = (:center, :bottom),
            offset = (0, 7), fontsize = 11, color = INK_SECONDARY)
    end
    ylims!(axis_speedup, 0, 1.15 * maximum(maximum(result["speedup_per_round"]) for result in results))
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

    summary = """
    # Transform batching on the GPU

    PrimitiveWetModel, Float32, $(first_result["grid"]), FFT + Legendre `SpectralTransform` at every truncation.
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
