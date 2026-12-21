#=
Figures of the PrimitiveWet resolution sweep (SYPD vs spectral truncation T) from the benchmark
results JSON produced by `SpeedyWeather/benchmark/manual_benchmarking.jl`. Included by
`generate_benchmarks_page.jl`, which renders one figure per number of layers L for the docs.

Run as a script to render all L next to each other in one compact figure, without building the docs:

    julia --project=SpeedyWeather/benchmark docs/benchmark_figures.jl [output path]

(`--project=docs` works as well). The file extension sets the format (.png, .pdf, .svg),
the default output is `docs/src/assets/benchmarks/primitivewet.png`.
=#

using JSON3, CairoMakie, SpeedyWeather

const BENCHMARK_RESULTS_PATH = joinpath(pkgdir(SpeedyWeather), "benchmark", "assets", "benchmark_results.json")
const DOCS_ASSETS_DIR = joinpath(@__DIR__, "src", "assets", "benchmarks")

# Stable arch ordering — matches manual_benchmarking.jl
const ARCH_ORDER = ["cpu-arm", "cpu-x86", "gpu-nvidia", "gpu-amd", "gpu-apple", "reactant-cpu", "reactant-nvidia-gpu", "reactant-amd-gpu", "reactant-tpu"]

# Names of the architecture labels in the legend of the figure rendered by running this file,
# passed as `architecture_names` to the figure functions. Labels without an entry are shown as they are.
const ARCHITECTURE_NAMES = Dict(
    "cpu-arm" => "ARM (Apple)",
    "cpu-x86" => "x86 (AMD)",
    "gpu-nvidia" => "Nvidia GPU",
    "gpu-amd" => "AMD GPU",
    "gpu-apple" => "Apple GPU",
    "reactant-cpu" => "Reactant x86 (32 cores)",
    "reactant-nvidia-gpu" => "Reactant Nvidia GPU",
)

function sorted_arch_labels(results)
    known = filter(in(keys(results)), ARCH_ORDER)
    extra = sort!([k for k in keys(results) if !(k in ARCH_ORDER)])
    return vcat(known, extra)
end

function load_results()
    isfile(BENCHMARK_RESULTS_PATH) || return Dict{String, Any}()
    try
        return Dict{String, Any}(JSON3.read(read(BENCHMARK_RESULTS_PATH, String), Dict{String, Any}))
    catch err
        @warn "Could not parse $BENCHMARK_RESULTS_PATH; rendering empty benchmarks page" exception = err
        return Dict{String, Any}()
    end
end

function overview_nlayers(all_results, labels)
    s = Set{Int}()
    for label in labels
        ov = get(all_results[label], "overview", nothing)
        ov === nothing && continue
        for l in ov["nlayers"]
            push!(s, Int(l))
        end
    end
    return sort!(collect(s))
end

# Average resolution in degrees (as `SpectralGrid` shows it) of the grid with `nlat` rings,
# the resolution sweep runs on the default grid. Inverts `get_nlat`: grids with an odd number
# of rings have nlat_half = (nlat + 1) ÷ 2 (Equator included), otherwise nlat_half = nlat ÷ 2
function resolution_degrees(nlat::Integer)
    Grid = SpeedyWeather.DEFAULT_GRID
    nlat_half = (nlat + RingGrids.nlat_odd(Grid)) ÷ 2
    return RingGrids.average_resolution(Grid, nlat_half)
end

# two significant digits below 10°, e.g. "3.5°", "0.7°", otherwise whole degrees, e.g. "11°"
format_degrees(degrees) = degrees < 10 ? "$(round(degrees, sigdigits = 2))°" : "$(round(Int, degrees))°"

# Each architecture contributes one line per spectral transform: the standard Legendre transform
# and Fourier transform (LT+FT, solid circles) and the matrix transform (MT, dashed diamonds)
const TRANSFORM_STYLES = (
    (transform = "default", short = "LT+FT", marker = :circle, linestyle = :solid),
    (transform = "matrix", short = "MT", marker = :diamond, linestyle = :dash),
)

# Lines of the same architecture share a colour, the architecture's index into `Makie.wong_colors()`,
# fixed so that it keeps its colour when other architectures are added or missing (as in the long-integration
# figure, SpeedyWeather/benchmark/plot_long_integration.jl). Architectures without an entry are coloured by
# their position `j` in `labels`.
const ARCHITECTURE_COLORS = Dict(
    "cpu-arm" => 1,
    "cpu-x86" => 2,
    "gpu-nvidia" => 3,
    "gpu-amd" => 4,
    "reactant-cpu" => 5,
    "reactant-nvidia-gpu" => 6,
    "gpu-apple" => 7,
)

function architecture_color(label, j::Integer)
    palette = Makie.wong_colors()
    return palette[mod1(get(ARCHITECTURE_COLORS, label, j), length(palette))]
end

# Legend entry showing a series' line style AND marker (scatterlines' auto-legend entry only renders as a solid line)
legend_element(color, style) = [
    LineElement(color = color, linestyle = style.linestyle, linewidth = 2),
    MarkerElement(color = color, marker = style.marker, markersize = 10),
]

# Plot SYPD vs T at `nlayers_target` into `ax`, one line per architecture and transform. The points
# of the top line (the one with the most points, of those the fastest) are labelled with their
# resolution in degrees, above and right of each point where the line has already descended (SYPD
# decreases with T). Returns the plotted series as (; label, color, style) and the upper axis limits
# that fit those labels, or `nothing` if no architecture had data at that L.
function plot_overview!(ax, all_results, labels, nlayers_target; fontsize = 12)
    series = []
    top_line = (xs = Int[], ys = Float64[], nlats = Int[])
    xmax, ymax = 0, 0.0
    for (j, label) in enumerate(labels)
        ov = get(all_results[label], "overview", nothing)
        ov === nothing && continue
        color = architecture_color(label, j)
        transforms = get(ov, "spectral_transform", fill("default", length(ov["truncation"])))

        for style in TRANSFORM_STYLES
            xs = Int[]
            ys = Float64[]
            nlats = Int[]
            for i in eachindex(ov["truncation"])
                Int(ov["nlayers"][i]) == nlayers_target || continue
                String(transforms[i]) == style.transform || continue
                s = ov["sypd"][i]
                (s isa Number && isfinite(s) && s > 0) || continue
                push!(xs, Int(ov["truncation"][i]))
                push!(ys, Float64(s))
                push!(nlats, Int(ov["nlat"][i]))
            end
            isempty(xs) && continue
            xmax, ymax = max(xmax, maximum(xs)), max(ymax, maximum(ys))
            order = sortperm(xs)
            scatterlines!(
                ax, xs[order], ys[order];
                color = color, marker = style.marker, linestyle = style.linestyle,
                linewidth = 2, markersize = 10,
            )
            if (length(xs), sum(log, ys)) > (length(top_line.xs), sum(log, top_line.ys; init = -Inf))
                top_line = (xs = xs[order], ys = ys[order], nlats = nlats[order])
            end
            push!(series, (; label, color, style))
        end
    end
    isempty(series) && return nothing
    for (x, y, nlat) in zip(top_line.xs, top_line.ys, top_line.nlats)
        text!(
            ax, x, y; text = format_degrees(resolution_degrees(nlat)),
            align = (:left, :bottom), offset = (4, 4), fontsize = fontsize, color = (:black, 0.6),
        )
    end
    # extend the axis up and right to fit the resolution labels
    limits = (x = 1.1 * xmax, y = max(2.5 * maximum(top_line.ys), 1.5 * ymax))
    return (; series, limits)
end

# One SYPD-vs-T figure for a given `nlayers_target`, as on the benchmarks page. The legend shows
# the architectures by their names in `architecture_names`, if they have one. Returns the path
# saved to, or `nothing` if no architecture had data at that L.
function write_overview_figure(
        all_results, labels, nlayers_target, png_path;
        architecture_names = Dict{String, String}(),
    )
    fig = Figure(size = (980, 480))
    ax = Axis(
        fig[1, 1];
        xlabel = "Spectral truncation T",
        ylabel = "SYPD (simulated years per wallclock day)",
        title = "PrimitiveWetModel, L=$nlayers_target",
        yscale = log10,
    )
    overview = plot_overview!(ax, all_results, labels, nlayers_target)
    overview === nothing && return nothing
    xlims!(ax, nothing, overview.limits.x)
    ylims!(ax, nothing, overview.limits.y)
    # next to the axis, as it has many entries. `patchsize` widens the swatch so the dash pattern reads clearly.
    Legend(
        fig[1, 2],
        [legend_element(s.color, s.style) for s in overview.series],
        ["$(get(architecture_names, s.label, s.label)) ($(s.style.short))" for s in overview.series];
        patchsize = (70, 15),
    )
    save(png_path, fig)
    return png_path
end

# All L next to each other in one compact figure: the panels share both axes (only the left
# one has y tick labels) and one legend underneath, which lists the architectures (colours)
# and transforms (line styles) separately, the architectures by their names in `architecture_names`
# if they have one. Returns the path saved to, or `nothing` if there was no data at all.
function write_overview_row_figure(
        all_results, labels, path;
        nlayers = overview_nlayers(all_results, labels),
        architecture_names = Dict{String, String}(),
        size = (1200, 460),
    )
    fig = Figure(; size, figure_padding = (4, 12, 4, 4))
    axes = Axis[]
    overviews = []
    for L in nlayers
        ax = Axis(
            fig[1, length(axes) + 1];
            title = "$L layers",
            ylabel = isempty(axes) ? "SYPD (simulated years per wallclock day)" : "",
            yscale = log10,
        )
        overview = plot_overview!(ax, all_results, labels, L; fontsize = 10)
        if overview === nothing     # free the slot for the next L
            delete!(ax)
            continue
        end
        push!(axes, ax)
        push!(overviews, overview)
    end
    isempty(axes) && return nothing

    linkaxes!(axes...)
    xmax = maximum(overview.limits.x for overview in overviews)
    ymax = maximum(overview.limits.y for overview in overviews)
    for ax in axes
        xlims!(ax, nothing, xmax)
        ylims!(ax, nothing, ymax)
    end
    for ax in axes[2:end]
        hideydecorations!(ax; grid = false, minorgrid = false, ticks = false, minorticks = false)
    end
    colgap!(fig.layout, 8)

    ncols = length(axes)
    Label(fig[2, 1:ncols], "Spectral truncation T")
    rowgap!(fig.layout, 1, 4)

    all_series = [s for overview in overviews for s in overview.series]
    architectures = unique((s.label, s.color) for s in all_series)
    transforms = unique(s.style for s in all_series)
    Legend(
        fig[3, 1:ncols],
        [
            [LineElement(color = color, linewidth = 3) for (_, color) in architectures],
            [legend_element(:gray30, style) for style in transforms],
        ],
        [[get(architecture_names, label, label) for (label, _) in architectures], [style.short for style in transforms]],
        ["Architecture", "Transform"];
        orientation = :horizontal, titleposition = :left, framevisible = false, nbanks = 2,
        patchsize = (40, 12), padding = (0, 0, 0, 0),
    )
    rowgap!(fig.layout, 2, 6)

    save(path, fig)
    return path
end

if abspath(PROGRAM_FILE) == @__FILE__
    results = load_results()
    isempty(results) && error("No benchmark results found in $BENCHMARK_RESULTS_PATH")
    path = isempty(ARGS) ? joinpath(DOCS_ASSETS_DIR, "primitivewet.png") : abspath(ARGS[1])
    mkpath(dirname(path))
    saved = write_overview_row_figure(results, sorted_arch_labels(results), path; architecture_names = ARCHITECTURE_NAMES)
    saved === nothing && error("No PrimitiveWet resolution sweep in $BENCHMARK_RESULTS_PATH")
    @info "Saved $saved"
end
