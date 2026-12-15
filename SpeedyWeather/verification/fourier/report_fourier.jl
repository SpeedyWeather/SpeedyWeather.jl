#=
Tables and figures of the results of `run_fourier.jl`: the time of a complete spectral transform with each of
the three Fourier transforms of the SpectralTransform with CUDA and with the MatrixSpectralTransform against
truncation, and how many times faster than with cuFFT without graphs, for both numbers of layers that were
transformed (73 and 8 by default).

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/fourier/report_fourier.jl

Reads `<results-dir>/T*L*.json` (default `fourier/results/`) and writes `fourier_summary.md`, `fourier.csv`
and one figure per number of layers, `fourier_<layers>_layers.{png,pdf}`, into `--figures-dir` (default
`fourier/figures/`).
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "Tables and figures of the spectral transforms on the GPU, see the comment at the top of report_fourier.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "--results-dir"
    help = "directory with the results files of run_fourier.jl"
    default = joinpath(@__DIR__, "results")
    "--figures-dir"
    help = "directory for the tables and the figures"
    default = joinpath(@__DIR__, "figures")
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

using CairoMakie
using Printf, Statistics
import JSON3

# The figures are formatted as the PrimitiveWet figures of the benchmarks page of the documentation (the row
# figure, `write_overview_row_figure`), whose helpers are reused: colour of the architecture (the Nvidia
# GPU's colour there), legend entries, resolution labels in degrees. Loads SpeedyWeather.
include(joinpath(@__DIR__, "..", "..", "..", "docs", "benchmark_figures.jl"))

const TRANSFORM_TYPES = ("fft", "fft_graphs", "dft", "matrix")
const REFERENCE_TRANSFORM_TYPE = "fft"         # the speedups are against it
# line styles of the transform types, as `TRANSFORM_STYLES` of benchmark_figures.jl: the Legendre transform (LT) with the
# truncated DFT, the default, as LT+FT there (solid circles), the matrix transform (MT) as there (dashed
# diamonds), the FFTs in styles of their own
const TRANSFORM_TYPE_STYLES = Dict(
    "dft" => (short = "LT + truncated DFT in bands (default)", marker = :circle, linestyle = :solid),
    "fft_graphs" => (short = "LT + cuFFT with graphs", marker = :utriangle, linestyle = :dashdot),
    "fft" => (short = "LT + cuFFT without graphs", marker = :rect, linestyle = :dot),
    "matrix" => (short = "MT", marker = :diamond, linestyle = :dash),
)
const LEGEND_ORDER = ("dft", "fft_graphs", "fft", "matrix")

"""Colour of the Nvidia GPU in the figures of the benchmarks page (`architecture_color`, which takes the
label too where the architectures have fixed colours, otherwise the position among the architectures of the
benchmark results)."""
function nvidia_color()
    labels = sorted_arch_labels(load_results())
    index = something(findfirst(==("gpu-nvidia"), labels), findfirst(==("gpu-nvidia"), ARCH_ORDER))
    return applicable(architecture_color, "gpu-nvidia", index) ? architecture_color("gpu-nvidia", index) : architecture_color(index)
end

function read_results(results_dir)
    files = filter(file -> occursin(r"^T\d+L\d+\.json$", file), readdir(results_dir))
    isempty(files) && error("No results files T*L*.json in $results_dir.")
    results = [JSON3.read(read(joinpath(results_dir, file), String), Dict{String, Any}) for file in files]
    return sort!(results, by = result -> (result["nlayers"], result["truncation"]))
end

batch(result, layers) = result["batches"][string(layers)]      # the transforms of `layers` layers of a truncation
# the timing of a transform type at a truncation; `nothing` if it was not run there (the matrix transform
# where its matrices don't fit)
timing_of(result, layers, transform_type) = get(batch(result, layers)["transform_types"], transform_type, nothing)
markdown_row(cells) = "| " * join(cells, " | ") * " |"
markdown_table(header, rows) = join([markdown_row(header), markdown_row(fill("---", length(header))), markdown_row.(rows)...], "\n")
format_ms(t) = @sprintf("%.3g", t)
format_ms(timing, key) = isnothing(timing) ? "-" : format_ms(timing[key])
format_time(timing) = isnothing(timing) ? "-" : @sprintf("%s (±%.0f%%)", format_ms(timing["both_ms"]), spread(timing) / 2)
format_speedup(speedups, transform_type) = haskey(speedups, transform_type) ? @sprintf("%.2f", speedups[transform_type]) : "-"
spread(timing) = 100 * (timing["both_ms_slowest"] - timing["both_ms_fastest"]) / timing["both_ms"]
# largest relative l2 difference over both directions of a comparison of the check, e.g. "dft_vs_fft_graphs"
largest_difference(check, comparison) = maximum(d["relative_l2"] for d in values(check[comparison]))
bitwise(check, comparison) = all(d["bitwise_identical"] for d in values(check[comparison]))
format_difference(check, comparison) = bitwise(check, comparison) ? "bitwise" : @sprintf("%.1e", largest_difference(check, comparison))
comparisons(check) = sort!([key for key in keys(check) if occursin("_vs_", key)])

function summary_table(results, layers)
    # the comparisons of the check of all truncations (the matrix transform is not in all)
    checks = sort!(unique!(reduce(vcat, [comparisons(batch(result, layers)["check"]) for result in results])))
    header = [
        "T", "Rings", "cuFFT [ms]", "cuFFT, graphs [ms]", "DFT in bands [ms]", "MT [ms]",
        "to grid [ms] (cuFFT / graphs / DFT / MT)", "to spectral [ms] (cuFFT / graphs / DFT / MT)",
        "Graphs against cuFFT", "DFT against cuFFT", "MT against cuFFT", "DFT against graphs", "DFT against MT",
        "Bands of the DFT", "Matrices of MT [GB]", "Graphs (to spectral / to grid)", ("Check: " * replace(check, "_" => " ") for check in checks)...,
    ]
    rows = map(results) do result
        b = batch(result, layers)
        fft, graphs, dft, matrix = (timing_of(result, layers, transform_type) for transform_type in TRANSFORM_TYPES)
        speedup = b["speedup_over_fft"]
        [
            string(result["truncation"]), string(result["nlat"]),
            format_time(fft), format_time(graphs), format_time(dft), format_time(matrix),
            join((format_ms(timing, "to_grid_ms") for timing in (fft, graphs, dft, matrix)), " / "),
            join((format_ms(timing, "to_spectral_ms") for timing in (fft, graphs, dft, matrix)), " / "),
            format_speedup(speedup, "fft_graphs"), format_speedup(speedup, "dft"), format_speedup(speedup, "matrix"),
            @sprintf("%.2f", speedup["dft"] / speedup["fft_graphs"]),
            isnothing(matrix) ? "-" : @sprintf("%.2f", speedup["dft"] / speedup["matrix"]),
            string(result["transform_types"]["dft"]["transform"]["dft_bands"]),
            @sprintf("%.2f%s", result["matrix_transform_bytes"] / 1.0e9, isnothing(matrix) ? " (not run)" : ""),
            @sprintf("%d / %d", graphs["graphs"]["forward"], graphs["graphs"]["inverse"]),
            (haskey(b["check"], check) ? format_difference(b["check"], check) : "-" for check in checks)...,
        ]
    end
    return markdown_table(header, rows)
end

function write_csv(path, results, all_layers)
    open(path, "w") do io
        println(
            io, "truncation,nlat,layers," * join(("to_grid_ms_$transform_type,to_spectral_ms_$transform_type,both_ms_$transform_type,both_ms_$(transform_type)_fastest,both_ms_$(transform_type)_slowest" for transform_type in TRANSFORM_TYPES), ",") *
                ",speedup_fft_graphs_over_fft,speedup_dft_over_fft,speedup_matrix_over_fft"
        )
        for layers in all_layers, result in results
            b = batch(result, layers)
            values = Any[result["truncation"], result["nlat"], layers]
            for transform_type in TRANSFORM_TYPES       # empty cells where a transform type was not run
                timing = timing_of(result, layers, transform_type)
                keys = ("to_grid_ms", "to_spectral_ms", "both_ms", "both_ms_fastest", "both_ms_slowest")
                append!(values, isnothing(timing) ? fill("", length(keys)) : [timing[key] for key in keys])
            end
            append!(values, (get(b["speedup_over_fft"], transform_type, "") for transform_type in ("fft_graphs", "dft", "matrix")))
            println(io, join(values, ","))
        end
    end
    return path
end

"""Two panels in a row as the PrimitiveWet row figure of the benchmarks page (`write_overview_row_figure`
in docs/benchmark_figures.jl), sharing the truncation axis, for the transforms of `layers` layers: the time
of a transform from spectral to grid and back with the four transform types against truncation, the fastest point of
every truncation labelled with the resolution in degrees, and how many times faster the transform is than
with cuFFT without graphs. The matrix transform ends where its matrices no longer fit on the device."""
function fourier_figure(results, layers; size = (1000, 460))
    color = nvidia_color()
    figure = Figure(; size, figure_padding = (4, 12, 4, 4))
    # truncations and values of a transform type where it was run
    series(transform_type, value) = (
        [result["truncation"] for result in results if !isnothing(timing_of(result, layers, transform_type))],
        [value(result) for result in results if !isnothing(timing_of(result, layers, transform_type))],
    )

    axis_time = Axis(figure[1, 1]; title = "$layers layers", ylabel = "Time of a transform to grid and back (ms)", yscale = log10)
    all_times = Float64[]
    for transform_type in TRANSFORM_TYPES
        style = TRANSFORM_TYPE_STYLES[transform_type]
        truncations, times = series(transform_type, result -> timing_of(result, layers, transform_type)["both_ms"])
        scatterlines!(axis_time, truncations, times; color, marker = style.marker, linestyle = style.linestyle, linewidth = 2, markersize = 10)
        append!(all_times, times)
    end
    for result in results       # the resolution labels below the fastest transform type of every truncation
        fastest = minimum(timing["both_ms"] for timing in values(batch(result, layers)["transform_types"]))
        text!(
            axis_time, result["truncation"], fastest; text = format_degrees(resolution_degrees(result["nlat"])),
            align = (:left, :top), offset = (4, -4), fontsize = 10, color = (:black, 0.6),
        )
    end
    ylims!(axis_time, minimum(all_times) / 2.5, 1.6 * maximum(all_times))       # fit the resolution labels

    axis_speedup = Axis(figure[1, 2]; title = "Speedup over LT + cuFFT without graphs", ylabel = "time with cuFFT without graphs / time")
    hlines!(axis_speedup, 1; color = (:black, 0.4), linewidth = 1)
    largest = 1.0
    for transform_type in TRANSFORM_TYPES
        transform_type == REFERENCE_TRANSFORM_TYPE && continue
        style = TRANSFORM_TYPE_STYLES[transform_type]
        truncations, speedups = series(transform_type, result -> batch(result, layers)["speedup_over_fft"][transform_type])
        isempty(speedups) && continue
        scatterlines!(axis_speedup, truncations, speedups; color, marker = style.marker, linestyle = style.linestyle, linewidth = 2, markersize = 10)
        # label only the largest and the last speedup (the low truncations are too close together for all),
        # above the point
        for i in unique([argmax(speedups), length(speedups)])
            text!(
                axis_speedup, truncations[i], speedups[i]; text = @sprintf("%.1f", speedups[i]),
                align = (:left, :bottom), offset = (4, 4), fontsize = 10, color = (:black, 0.6),
            )
        end
        largest = max(largest, maximum(speedups))
    end
    ylims!(axis_speedup, 0, 1.2 * largest)

    linkxaxes!(axis_time, axis_speedup)
    xlims!(axis_time, nothing, 1.1 * maximum(result["truncation"] for result in results))
    Label(figure[2, 1:2], "Spectral truncation T")
    rowgap!(figure.layout, 1, 4)
    Legend(
        figure[3, 1:2],
        [[LineElement(; color, linewidth = 3)], [legend_element(:gray30, TRANSFORM_TYPE_STYLES[transform_type]) for transform_type in LEGEND_ORDER]],
        [[ARCHITECTURE_NAMES["gpu-nvidia"]], [TRANSFORM_TYPE_STYLES[transform_type].short for transform_type in LEGEND_ORDER]],
        ["Architecture", "Spectral transform"];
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
    all_layers = Int.(first_result["layers"])
    settings = first_result["settings"]
    packages = first_result["packages"]
    versions = join(("$key $(packages[key])" for key in ("SpeedyWeather", "SpeedyTransforms", "CUDA") if haskey(packages, key)), ", ")
    commits = unique(result["git"]["commit"] for result in results)
    reference = batch(first_result, first(all_layers))["check"]["reference"]

    summary = """
    # Spectral transforms on the GPU

    Time of a complete spectral transform (Legendre and Fourier transform) in Float32 on the
    $(first_result["grid"]) with CUDA, with four types of transform, each as a model with
    $(first_result["nlayers"]) layers builds it. Three are the `SpectralTransform` with different Fourier transforms (the Legendre transform, LT, is the
    default of the truncation in all). cuFFT: one FFT per latitude ring and hemisphere, launched one by one
    (`dft_bands = 0, gpu_graphs = false`). cuFFT, graphs: the same FFTs replayed from CUDA graphs
    (`gpu_graphs = true`). DFT in bands: the truncated discrete Fourier transform as batched matrix products
    (`dft_bands > 0`, the default). The fourth, MT, is the `MatrixSpectralTransform`, one dense matrix per
    direction; it is not run where its two matrices need more than
    $(round(Int, 100 * settings["matrix_memory_share"])) % of the memory of the device. The times are those of a
    transform from spectral to grid plus one from grid to spectral (each also given alone), medians over all
    timed runs ($(settings["repeats"]) per transform type and round, $(settings["rounds"]) rounds with rotating order); ± is half
    the spread (slowest - fastest) of the timed runs. The columns "against" are ratios of these times. Check:
    largest relative l2 difference of the results of both directions to those of `$reference`, of the other
    transform types and, as yardstick, of the CPU transform.

    Device: $(first_result["device"]). Julia $(first_result["julia"]); $versions. Commit(s): $(join(commits, ", ")).
    """
    for layers in all_layers
        summary *= "\n## Transforms of $layers layers\n\n" * summary_table(results, layers) * "\n"
    end
    write(joinpath(figures_dir, "fourier_summary.md"), summary)
    write_csv(joinpath(figures_dir, "fourier.csv"), results, all_layers)
    written = ["fourier_summary.md", "fourier.csv"]
    for layers in all_layers
        figure = fourier_figure(results, layers)
        for extension in ("png", "pdf")
            save(joinpath(figures_dir, "fourier_$(layers)_layers.$extension"), figure; px_per_unit = 2)
        end
        push!(written, "fourier_$(layers)_layers.{png,pdf}")
    end
    println(summary)
    println("Wrote into $figures_dir: ", join(written, ", "))
    return nothing
end

main()
