#=
Figure of the long integrations (long_integration.jl): SYPD against the simulated period, the median of the timed
runs with the range from the slowest to the fastest run, every point labelled with the median wallclock time of a
run, and the short benchmark run as a dashed line. Style as the resolution-sweep figure of the paper
(docs/benchmark_figures.jl): CairoMakie, Reactant Nvidia GPU in the same colour. Runs on its own (no GPU needed),
from the repository root:

    julia --project=SpeedyWeather/benchmark SpeedyWeather/benchmark/plot_long_integration.jl [OUTDIR]

writes OUTDIR/long_integration.pdf and .png from OUTDIR/results.json, OUTDIR defaults to
SpeedyWeather/benchmark/assets/long_integration.
=#

using CairoMakie, JSON3, Statistics

# Reactant Nvidia GPU in the resolution-sweep figure (6th architecture of `Makie.wong_colors()`, docs/benchmark_figures.jl)
const REACTANT_NVIDIA_COLOR = Makie.wong_colors()[6]

# "29 s", "1.5 min", "4.9 min"
format_duration(seconds) = seconds < 60 ? "$(round(Int, seconds)) s" : "$(round(seconds / 60, sigdigits = 2)) min"

function plot_long_integration(results_path, figure_paths; size = (560, 340))
    results = JSON3.read(read(results_path, String))
    dt = results.meta.dt
    sypd(seconds, n_steps) = dt * n_steps / (seconds * 365.25)
    statistics(run) = (
        median = sypd(median(run.times), run.n_steps),
        min = sypd(maximum(run.times), run.n_steps),        # slowest run
        max = sypd(minimum(run.times), run.n_steps),        # fastest run
        seconds = median(run.times),
    )

    runs = results.runs
    years = [run.years for run in runs]
    stats = statistics.(runs)
    all(all(run.finite) for run in runs) || @warn "Some runs ended with NaN/Inf, see $results_path"

    fig = Figure(; size, figure_padding = (4, 12, 4, 4))
    ax = Axis(
        fig[1, 1];
        xlabel = "Simulated period [years]",
        ylabel = "SYPD (simulated years per wallclock day)",
        xticks = years,
        ytickformat = values -> [string(round(Int, value)) for value in values],
    )
    ymax = maximum(s.max for s in stats)
    entries, labels = [], String[]

    # the short benchmark run (resolution sweep, T32L8) as a reference
    if haskey(results, :reference)
        reference = statistics(results.reference)
        hlines!(ax, reference.median; color = :gray40, linestyle = :dash, linewidth = 1.5)
        push!(entries, LineElement(color = :gray40, linestyle = :dash, linewidth = 1.5))
        push!(labels, "benchmark runs ($(round(Int, results.reference.period_days)) days)")
        ymax = max(ymax, reference.max)
    end

    # median of the timed runs with the range of all, labelled below with the median wallclock time of a run
    color = REACTANT_NVIDIA_COLOR
    rangebars!(ax, years, [s.min for s in stats], [s.max for s in stats]; color, whiskerwidth = 6, linewidth = 1.5)
    scatterlines!(ax, years, [s.median for s in stats]; color, marker = :circle, linewidth = 2, markersize = 9)
    text!(
        ax, years, [s.min for s in stats]; text = [format_duration(s.seconds) for s in stats],
        align = (:center, :top), offset = (0, -4), fontsize = 9, color = (:black, 0.6),
    )
    pushfirst!(entries, [LineElement(; color, linewidth = 2), MarkerElement(; color, marker = :circle, markersize = 9)])
    pushfirst!(labels, "long integrations")

    # linear from 0, so that a constant SYPD reads as a flat line
    ylims!(ax, 0, 1.2 * ymax)
    xlims!(ax, first(years) - 5, last(years) + 5)
    axislegend(ax, entries, labels; position = :rb, framevisible = false, patchsize = (25, 12), labelsize = 11)

    for path in figure_paths
        save(path, fig)
        @info "Saved $path"
    end
    return fig
end

if abspath(PROGRAM_FILE) == @__FILE__
    outdir = isempty(ARGS) ? joinpath(@__DIR__, "assets", "long_integration") : abspath(ARGS[1])
    plot_long_integration(joinpath(outdir, "results.json"), [joinpath(outdir, "long_integration.pdf"), joinpath(outdir, "long_integration.png")])
end
