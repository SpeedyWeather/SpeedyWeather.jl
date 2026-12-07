#=
Compare the Jablonowski-Williamson runs of `run.jl`: every run in `<results-dir>/jw_T<T>L<L>/`
against the reference (variant `cpu`, unperturbed), with the perturbed runs of the reference
variant (`cpu_seed<N>`) as the noise floor. There is no list of variants in here: every
unperturbed run of another variant that is found is compared. Writes into `<figures-dir>`:

    jw_summary.md                          tables: runs, day-0 differences, l2 differences at the
                                           table days with their ratio to the noise floor, mass check
    jw_T<T>L<L>_differences.csv            all differences (l2 and max norm) per run, day and variable, and
                                           the absolute difference of the global-mean surface pressure
    jw_T<T>L<L>_differences.{png,pdf}      l2 differences against time, per variable
    jw_differences_surface_pressure.{png,pdf}   l2 surface-pressure difference, one panel per resolution
    jw_T<T>L<L>_maps_day<D>.{png,pdf}      surface pressure, vorticity and surface-pressure difference
                                           to the reference at day D, one row per run

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/compare_jw.jl \
        --results-dir DIR --figures-dir DIR

Differences are taken on the native grid in Float64 after converting the stored Float32 values
(surface pressure = exp(log surface pressure) / 100 in hPa, vorticity divided by its scale).
l2 = area-weighted root mean square of the difference (solid angle of every grid point), max =
largest absolute difference.
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "Compare the Jablonowski-Williamson verification runs, see the comment at the top of compare_jw.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "--results-dir"
    default = joinpath(@__DIR__, "results")
    "--figures-dir"
    default = joinpath(@__DIR__, "figures")
    "--reference"
    help = "variant of the reference run, its perturbed runs are the noise floor"
    default = "cpu"
    "--resolutions"
    help = "comma-separated, e.g. T64L8,T256L24, default: all found"
    default = ""
    "--table-days"
    help = "days of the summary table"
    default = "5,7,9"
    "--map-day"
    help = "day of the maps"
    arg_type = Int
    default = 9
    "--result-days"
    help = "the days up to this one are the result, later days are shaded in the figures"
    arg_type = Int
    default = 9
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

using SpeedyWeather, CairoMakie, Printf, Statistics, Dates
include(joinpath(@__DIR__, "..", "common.jl"))
include(joinpath(@__DIR__, "..", "variants.jl"))    # only for the labels of the variants in the figures

const VARIABLES = (
    (name = "surface_pressure", field = "pressure", label = "Surface pressure", units = "hPa", convert = x -> exp.(x) ./ 100),
    (name = "vorticity", field = "vorticity", label = "Lowest-layer vorticity", units = "s⁻¹", convert = identity),
    (name = "temperature", field = "temperature", label = "Lowest-layer temperature", units = "K", convert = identity),
)

# the 4th panel of the difference figures: the mass check
const MASS_PANEL = (name = "global_mean_surface_pressure", label = "Global-mean surface pressure", units = "hPa")
const PANELS = (VARIABLES..., MASS_PANEL)

# COLORS AND MARKERS: categorical slots in fixed order (validated: the first three pass all-pairs CVD
# checks), assigned to the compared variants in alphabetical order; markers as a second encoding
const SLOT_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
const MARKERS = [:circle, :utriangle, :rect, :diamond, :dtriangle, :star5, :pentagon, :xcross]
const NOISE_COLOR = "#9c9c9c"               # perturbed reference runs: neutral gray band
const INK, INK_SECONDARY, GRID_COLOR = "#191919", "#666666", "#e7e7e7"
# diverging: blue arm, gray midpoint, red arm (equal steps per arm)
const DIVERGING = cgrad(["#0e3d7e", "#257de0", "#9dc8f7", "#efefef", "#f5a3a3", "#ec4647", "#8f1d1e"])

# LOADING
struct Run
    meta::Dict{String, Any}
    data::Array{Float32, 3}
end
name(run::Run) = run.meta["run"]
variant(run::Run) = run.meta["variant"]
seed(run::Run) = run.meta["seed"]

# NAMES IN THE FIGURES: the variant's label as recorded in the results file, else from the registry
# (`label` in variants.jl), else the variant's name; perturbed runs are "<label> perturbed"
variant_label(variant::AbstractString) = haskey(VARIANTS, variant) ? get(VARIANTS[variant], :label, variant) : variant
label(run::Run) = get(run.meta, "variant_label", variant_label(variant(run))) * (seed(run) > 0 ? " perturbed" : "")
days(run::Run) = Float64.(run.meta["snapshots"]["days"])
nsnapshots(run::Run) = size(run.data, 3)
field(run::Run, variable) = variable.convert(field_of_run(run.meta, run.data, variable.field))

function load_runs(directory)
    runs = Run[]
    for file in sort(readdir(directory))
        endswith(file, ".json") || continue
        meta, data = read_run(joinpath(directory, file))
        meta["status"] == "complete" || @warn "$(meta["run"]) in $directory is $(meta["status"]), $(size(data, 3)) snapshots"
        push!(runs, Run(meta, data))
    end
    return runs
end

# All runs must take the same time steps on the same grid as the reference
function check_consistency(reference::Run, run::Run)
    for (group, key) in (
            ("time_stepping", "dt_millisec"), ("time_stepping", "spin_up_steps"), ("time_stepping", "steps_per_snapshot"),
            ("time_stepping", "snapshot_interval_millisec"), ("time_stepping", "start_time"),
            ("resolution", "grid"), ("resolution", "nlat_half"), ("resolution", "NF"),
        )
        reference.meta[group][key] == run.meta[group][key] ||
            error("$(name(run)): $group.$key = $(run.meta[group][key]) differs from the reference's $(reference.meta[group][key]).")
    end
    n = min(nsnapshots(reference), nsnapshots(run))
    reference.meta["snapshots"]["step_counters"][1:n] == run.meta["snapshots"]["step_counters"][1:n] ||
        error("$(name(run)): the snapshots are at other step counts than the reference's.")
    return nothing
end

global_mean_surface_pressure(run::Run, weights) =
    [mean_area(col, weights) for col in eachcol(field(run, VARIABLES[1]))]

# DIFFERENCES of `run` to `reference` per snapshot, one entry per panel: (; variable, days, l2, max) for
# every variable (area-weighted rms and largest absolute difference) and, last, the absolute difference
# of the global-mean surface pressure (the mass check, in both `l2` and `max`)
function differences(reference::Run, run::Run, weights)
    n = min(nsnapshots(reference), nsnapshots(run))
    run_days = days(run)[1:n]
    fields = map(VARIABLES) do variable
        reference_field, run_field = field(reference, variable), field(run, variable)
        difference = run_field[:, 1:n] .- reference_field[:, 1:n]
        l2 = [l2_area(difference[:, i], weights) for i in 1:n]
        maxnorm = [maximum(abs, difference[:, i]) for i in 1:n]
        (; variable = variable.name, days = run_days, l2, max = maxnorm)
    end
    mean_difference = abs.(global_mean_surface_pressure(run, weights)[1:n] .- global_mean_surface_pressure(reference, weights)[1:n])
    return (fields..., (; variable = MASS_PANEL.name, days = run_days, l2 = mean_difference, max = mean_difference))
end

# GROWTH RATE: e-folding time of a difference, least-squares fit of log(l2) against the day over
# [first_day, last_day] (from day GROWTH_FIT_START on, after the adjustment of the first days)
const GROWTH_FIT_START = 3
function efolding_time(days, l2, first_day, last_day)
    use = findall(i -> first_day <= days[i] <= last_day && l2[i] > 0, eachindex(days))
    length(use) < 2 && return NaN
    x, y = days[use], log.(l2[use])
    slope = sum((x .- mean(x)) .* (y .- mean(y))) / sum(abs2, x .- mean(x))
    return 1 / slope
end

# TABLE HELPERS
sci(x) = isnan(x) ? "–" : x == 0 ? "0" : @sprintf("%.2e", x)
ratio(x) = isnan(x) ? "–" : @sprintf("%.2f", x)
markdown_row(cells) = "| " * join(cells, " | ") * " |"
markdown_table(header, rows) = join([markdown_row(header), markdown_row(fill("---", length(header))), markdown_row.(rows)...], "\n")

function transform_summary(meta)
    transform = meta["transform"]
    options = String[]
    for key in ("legendre_bands", "dft_bands", "dft_shift", "full_precision", "gpu_graphs")
        haskey(transform, key) && push!(options, "$key = $(something(transform[key], 0))")
    end
    return transform["type"] * (isempty(options) ? "" : " (" * join(options, ", ") * ")")
end

function versions_summary(meta)
    packages = meta["software"]["packages"]
    keys_shown = filter(key -> haskey(packages, key), ["SpeedyWeather", "SpeedyTransforms", "CUDA", "Reactant", "Reactant_jll"])
    return "Julia $(meta["software"]["julia"]); " * join(["$key $(packages[key])" for key in keys_shown], ", ")
end

# FIGURES
function style_axis!(axis)
    axis.xgridcolor = GRID_COLOR
    axis.ygridcolor = GRID_COLOR
    axis.xlabelcolor = INK_SECONDARY
    axis.ylabelcolor = INK_SECONDARY
    axis.xticklabelcolor = INK_SECONDARY
    axis.yticklabelcolor = INK_SECONDARY
    axis.titlecolor = INK
    axis.leftspinecolor = "#c2c2c2"
    axis.bottomspinecolor = "#c2c2c2"
    axis.topspinevisible = false
    axis.rightspinevisible = false
    return axis
end

positive(x) = [v > 0 ? v : NaN for v in x]     # zeros can't be shown on a log axis

"""Plot the l2 differences of one variable: the noise-floor band (min-max of the perturbed
reference runs) with its members as thin lines, and one line per compared variant."""
function plot_differences!(axis, comparison, variable_index; result_days, label_lines = true)
    (; members, compared, colors, markers) = comparison
    last_day = maximum(maximum(d[variable_index].days) for d in vcat(members, compared) |> collect; init = 0.0)
    vspan!(axis, [result_days + 0.5], [max(last_day, result_days + 1)]; color = ("#f2f2f2", 1.0))
    if !isempty(members)
        n = minimum(length(d[variable_index].l2) for d in members)
        member_l2 = reduce(hcat, [d[variable_index].l2[1:n] for d in members])
        member_days = members[1][variable_index].days[1:n]
        lower, upper = positive(vec(minimum(member_l2, dims = 2))), positive(vec(maximum(member_l2, dims = 2)))
        valid = .!isnan.(lower) .& .!isnan.(upper)
        any(valid) && band!(axis, member_days[valid], lower[valid], upper[valid]; color = (NOISE_COLOR, 0.35))
        for d in members
            lines!(axis, d[variable_index].days, positive(d[variable_index].l2); color = NOISE_COLOR, linewidth = 1)
        end
    end
    for (i, d) in enumerate(compared)
        scatterlines!(
            axis, d[variable_index].days, positive(d[variable_index].l2);
            color = colors[i], linewidth = 2, marker = markers[i], markersize = 9,
            strokecolor = :white, strokewidth = 1,
        )
    end
    return axis
end

function legend_entries(comparison; reference)
    (; members, compared_labels, colors, markers) = comparison
    elements, labels = Any[], String[]
    for (i, compared_label) in enumerate(compared_labels)
        push!(elements, [LineElement(color = colors[i], linewidth = 2), MarkerElement(color = colors[i], marker = markers[i], markersize = 9, strokecolor = :white, strokewidth = 1)])
        push!(labels, "$compared_label − $reference")
    end
    if !isempty(members)
        push!(elements, [PolyElement(color = (NOISE_COLOR, 0.35)), LineElement(color = NOISE_COLOR, linewidth = 1)])
        push!(labels, "$reference perturbed (rel. $(members_perturbation(comparison))) − $reference, $(length(members)) seed$(length(members) == 1 ? "" : "s")")
    end
    return elements, labels
end

members_perturbation(comparison) = @sprintf("%.0e", comparison.perturbation)

function differences_figure(comparison, resolution; reference, result_days)
    figure = Figure(size = (1600, 420), fontsize = 13)
    for (j, panel) in enumerate(PANELS)
        mass = panel === MASS_PANEL
        axis = Axis(
            figure[1, j]; yscale = log10, xlabel = "day", title = panel.label, xticks = 0:3:30,
            ylabel = mass ? "|difference of the global mean| [$(panel.units)]" : "rms difference [$(panel.units)]",
        )
        style_axis!(axis)
        plot_differences!(axis, comparison, j; result_days)
    end
    elements, labels = legend_entries(comparison; reference)
    Legend(figure[2, 1:length(PANELS)], elements, labels; orientation = :horizontal, framevisible = false, labelcolor = INK_SECONDARY)
    return figure
end

function surface_pressure_figure(comparisons, resolutions; reference, result_days)
    figure = Figure(size = (520 * length(resolutions), 420), fontsize = 13)
    axes = Axis[]
    for (j, resolution) in enumerate(resolutions)
        axis = Axis(figure[1, j]; yscale = log10, xlabel = "day", title = resolution, ylabel = j == 1 ? "rms surface-pressure difference [hPa]" : "", xticks = 0:3:30)
        style_axis!(axis)
        plot_differences!(axis, comparisons[resolution], 1; result_days)
        push!(axes, axis)
    end
    length(axes) > 1 && linkyaxes!(axes...)
    # one legend for all panels: the union of the variants (their colors are assigned over all resolutions)
    elements, labels = legend_entries(comparisons[first(resolutions)]; reference)
    Legend(figure[2, 1:length(resolutions)], elements, labels; orientation = :horizontal, framevisible = false, labelcolor = INK_SECONDARY, nbanks = 2)
    return figure
end

# MAPS: interpolated to a full Clenshaw-Curtis grid of the same nlat_half for plotting only
function to_lonlat(values::AbstractVector, meta; latitude_range)
    Grid = getfield(RingGrids, Symbol(meta["resolution"]["grid"]))
    nlat_half = meta["resolution"]["nlat_half"]
    native = zeros(Float64, Grid(nlat_half))
    native.data .= values
    full = RingGrids.interpolate(FullClenshawGrid, nlat_half, native)
    nlon, nlat = RingGrids.get_nlon(FullClenshawGrid, nlat_half), RingGrids.get_nlat(FullClenshawGrid, nlat_half)
    matrix = reshape(Vector(full.data), nlon, nlat)
    latitudes = RingGrids.get_latd(FullClenshawGrid, nlat_half)      # north to south
    longitudes = RingGrids.get_lond(FullClenshawGrid, nlat_half)
    order = reverse(eachindex(latitudes))                           # south to north for plotting
    latitudes, matrix = latitudes[order], matrix[:, order]
    keep = first(latitude_range) .<= latitudes .<= last(latitude_range)
    return longitudes, latitudes[keep], matrix[:, keep]
end

symmetric_limits(x) = (m = maximum(abs, filter(isfinite, x)); m == 0 ? (-1.0, 1.0) : (-m, m))

function maps_figure(runs_shown, labels, difference_runs, reference::Run, day; latitude_range = (20, 80))
    index_of_day(run) = findfirst(d -> isapprox(d, day), days(run))
    rows = length(runs_shown)
    figure = Figure(size = (1500, 230 * rows + 120), fontsize = 13)
    surface_pressure(run) = field(run, VARIABLES[1])[:, index_of_day(run)]
    vorticity(run) = field(run, VARIABLES[2])[:, index_of_day(run)] .* 1e5
    reference_pressure = surface_pressure(reference)

    pressures = [to_lonlat(surface_pressure(run), run.meta; latitude_range) for run in runs_shown]
    vorticities = [to_lonlat(vorticity(run), run.meta; latitude_range) for run in runs_shown]
    pressure_differences = [to_lonlat(surface_pressure(run) .- reference_pressure, run.meta; latitude_range) for run in difference_runs]

    pressure_deviation = maximum(maximum(abs, p[3] .- 1000) for p in pressures)
    pressure_limits = (1000 - pressure_deviation, 1000 + pressure_deviation)
    vorticity_limits = (-1, 1) .* maximum(maximum(abs, v[3]) for v in vorticities)
    difference_limits = symmetric_limits(reduce(vcat, [vec(d[3]) for d in pressure_differences]))

    local pressure_plot, vorticity_plot, difference_plot
    for i in 1:rows
        kwargs(column) = (; xticks = 0:60:360, yticks = 20:20:80, aspect = AxisAspect(3), title = column, xlabel = i == rows ? "longitude [°E]" : "", ylabel = "latitude [°N]")
        axis1 = style_axis!(Axis(figure[i, 1]; kwargs("$(labels[i]): surface pressure")...))
        longitudes, latitudes, values = pressures[i]
        pressure_plot = heatmap!(axis1, longitudes, latitudes, values; colormap = DIVERGING, colorrange = pressure_limits)
        contour!(axis1, longitudes, latitudes, values; levels = 940:8:1024, color = (INK, 0.6), linewidth = 0.6)

        axis2 = style_axis!(Axis(figure[i, 2]; kwargs("$(labels[i]): lowest-layer vorticity")...))
        longitudes, latitudes, values = vorticities[i]
        vorticity_plot = heatmap!(axis2, longitudes, latitudes, values; colormap = DIVERGING, colorrange = vorticity_limits)

        axis3 = style_axis!(Axis(figure[i, 3]; kwargs("$(label(difference_runs[i])) − $(label(reference)): surface pressure")...))
        longitudes, latitudes, values = pressure_differences[i]
        difference_plot = heatmap!(axis3, longitudes, latitudes, values; colormap = DIVERGING, colorrange = difference_limits)
    end
    Colorbar(figure[rows + 1, 1], pressure_plot; vertical = false, label = "hPa", flipaxis = false, width = Relative(0.8))
    Colorbar(figure[rows + 1, 2], vorticity_plot; vertical = false, label = "10⁻⁵ s⁻¹", flipaxis = false, width = Relative(0.8))
    Colorbar(figure[rows + 1, 3], difference_plot; vertical = false, label = "hPa", flipaxis = false, width = Relative(0.8))
    return figure
end

function save_figure(figures_dir, basename, figure)
    for extension in ("png", "pdf")
        save(joinpath(figures_dir, "$basename.$extension"), figure; px_per_unit = 2)
    end
    println("  wrote $(joinpath(figures_dir, basename)).{png,pdf}")
    return nothing
end

# MAIN
function main(; results_dir, figures_dir, reference_variant, resolutions, table_days, map_day, result_days)
    mkpath(figures_dir)
    directories = filter(d -> startswith(d, "jw_") && isdir(joinpath(results_dir, d)), readdir(results_dir))
    isempty(resolutions) || (directories = filter(d -> d[4:end] in resolutions, directories))
    isempty(directories) && error("No jw_* results in $results_dir.")
    # sort by truncation, then layers
    resolution_key(d) = Tuple(parse.(Int, match(r"T(\d+)L(\d+)", d).captures))
    sort!(directories, by = resolution_key)

    # colors and markers per compared variant, over all resolutions
    all_compared = String[]
    loaded = Dict{String, Vector{Run}}()
    for directory in directories
        loaded[directory] = load_runs(joinpath(results_dir, directory))
        append!(all_compared, [variant(run) for run in loaded[directory] if seed(run) == 0 && variant(run) != reference_variant])
    end
    all_compared = sort(unique(all_compared))
    length(all_compared) > length(SLOT_COLORS) && error("More than $(length(SLOT_COLORS)) variants: fold or facet them.")
    color_of = Dict(v => SLOT_COLORS[i] for (i, v) in enumerate(all_compared))
    marker_of = Dict(v => MARKERS[i] for (i, v) in enumerate(all_compared))

    summary = IOBuffer()
    println(summary, "# Jablonowski-Williamson baroclinic wave: differences to the $reference_variant reference\n")
    println(summary, "Generated by `compare_jw.jl` on $(Dates.format(now(), "yyyy-mm-dd HH:MM")) from `$results_dir`.")
    println(summary, "l2 = area-weighted root-mean-square difference to the reference run (unperturbed `$reference_variant`), ")
    println(summary, "noise floor = the same for the `$reference_variant` runs with a perturbed initial vorticity (min-max over the seeds), ")
    println(summary, "ratio = l2 / mean l2 of the noise-floor runs at the same day.\n")

    comparisons = Dict{String, Any}()
    for directory in directories
        resolution = directory[4:end]
        runs = loaded[directory]
        references = filter(run -> variant(run) == reference_variant && seed(run) == 0, runs)
        length(references) == 1 || (@warn "No reference run $reference_variant in $directory, skipped."; continue)
        reference = only(references)
        member_runs = filter(run -> variant(run) == reference_variant && seed(run) > 0, runs)
        compared_runs = sort(filter(run -> variant(run) != reference_variant && seed(run) == 0, runs), by = variant)
        ignored = filter(run -> variant(run) != reference_variant && seed(run) > 0, runs)
        isempty(ignored) || @warn "Perturbed runs of other variants are not compared yet: $(join(name.(ignored), ", "))"
        foreach(run -> check_consistency(reference, run), vcat(member_runs, compared_runs))

        weights = area_weights(reference.meta["resolution"]["grid"], reference.meta["resolution"]["nlat_half"])
        members = [differences(reference, run, weights) for run in member_runs]
        compared = [differences(reference, run, weights) for run in compared_runs]
        perturbation = isempty(member_runs) ? NaN : member_runs[1].meta["perturbation"]["relative_amplitude"]
        comparisons[resolution] = (;
            members, compared, compared_labels = label.(compared_runs), perturbation,
            colors = [color_of[variant(run)] for run in compared_runs],
            markers = [marker_of[variant(run)] for run in compared_runs],
        )

        # CSV of all differences
        open(joinpath(figures_dir, "jw_$(resolution)_differences.csv"), "w") do io
            println(io, "resolution,run,variant,seed,day,variable,l2,max")
            for (run, d) in zip(vcat(member_runs, compared_runs), vcat(members, compared))
                for v in d, i in eachindex(v.days)
                    @printf(io, "%s,%s,%s,%d,%.4f,%s,%.6e,%.6e\n", resolution, name(run), variant(run), seed(run), v.days[i], v.variable, v.l2[i], v.max[i])
                end
            end
        end

        # SUMMARY TABLES
        println(summary, "## $resolution\n")
        println(summary, "### Runs\n")
        run_rows = [
            [
                    name(run), run.meta["device"], transform_summary(run.meta),
                    string(run.meta["time_stepping"]["dt_millisec"] ÷ 1000), string(get(run.meta["time_stepping"], "steps_taken", "–")),
                    run.meta["status"], first(run.meta["software"]["git"]["commit"], 9) * (isempty(run.meta["software"]["git"]["modified_tracked_files"]) ? "" : " (modified)"),
                    versions_summary(run.meta),
                ] for run in vcat([reference], member_runs, compared_runs)
        ]
        println(summary, markdown_table(["run", "device", "transform", "Δt [s]", "steps", "status", "commit", "versions"], run_rows), "\n")

        println(summary, "### Day 0\n")
        day0_rows = [
            vcat([name(run)], [string(sci(v.l2[1]), " / ", sci(v.max[1])) for v in d[1:length(VARIABLES)]])
                for (run, d) in zip(vcat(member_runs, compared_runs), vcat(members, compared))
        ]
        println(summary, markdown_table(["run", ("$(v.label) l2 / max [$(v.units)]" for v in VARIABLES)...], day0_rows), "\n")

        for (j, variable) in enumerate(VARIABLES)
            println(summary, "### $(variable.label): l2 difference [$(variable.units)]\n")
            header = ["run"]
            for day in table_days
                append!(header, ["day $day", "noise floor day $day", "ratio day $day"])
            end
            rows = Vector{String}[]
            for (run, d) in zip(compared_runs, compared)
                row = [name(run)]
                for day in table_days
                    i = findfirst(x -> isapprox(x, day), d[j].days)
                    floor_values = Float64[]
                    for m in members
                        k = findfirst(x -> isapprox(x, day), m[j].days)
                        isnothing(k) || push!(floor_values, m[j].l2[k])
                    end
                    value = isnothing(i) ? NaN : d[j].l2[i]
                    floor_text = isempty(floor_values) ? "–" : "$(sci(minimum(floor_values)))–$(sci(maximum(floor_values)))"
                    append!(row, [sci(value), floor_text, isempty(floor_values) ? "–" : ratio(value / mean(floor_values))])
                end
                push!(rows, row)
            end
            println(summary, markdown_table(header, rows), "\n")
        end

        println(summary, "### Growth of the differences: e-folding time [days], log-linear fit over days $(GROWTH_FIT_START)-$result_days\n")
        growth_rows = Vector{String}[]
        for (run, d) in zip(vcat(member_runs, compared_runs), vcat(members, compared))
            push!(growth_rows, vcat([name(run)], [@sprintf("%.2f", efolding_time(v.days, v.l2, GROWTH_FIT_START, result_days)) for v in d[1:length(VARIABLES)]]))
        end
        println(summary, markdown_table(["run", (v.label for v in VARIABLES)...], growth_rows), "\n")

        println(summary, "### Mass check: global-mean surface pressure [hPa]\n")
        reference_mean = global_mean_surface_pressure(reference, weights)
        mass_rows = Vector{String}[]
        for run in vcat([reference], member_runs, compared_runs)
            means = global_mean_surface_pressure(run, weights)
            n = min(length(means), length(reference_mean))
            result_range = findall(d -> d <= result_days, days(run)[1:n])
            push!(
                mass_rows, [
                    name(run), @sprintf("%.5f", means[1]), @sprintf("%.5f", means[n]), @sprintf("%+.2e", means[n] - means[1]),
                    sci(maximum(abs, means[result_range] .- reference_mean[result_range])),
                    @sprintf("%+.2e", means[n] - reference_mean[n]), @sprintf("%.0f", days(run)[n]),
                ]
            )
        end
        println(
            summary, markdown_table(
                ["run", "day 0", "last day", "drift (last − day 0)", "max abs difference to the reference, days 0-$result_days", "last day − reference", "last day"],
                mass_rows
            ), "\n"
        )

        # FIGURES
        save_figure(figures_dir, "jw_$(resolution)_differences", differences_figure(comparisons[resolution], resolution; reference = variant_label(reference_variant), result_days))
        if all(run -> any(d -> isapprox(d, map_day), days(run)), vcat([reference], compared_runs))
            runs_shown = vcat([reference], compared_runs)
            # difference column: a perturbed reference run for the reference's row (the noise floor), then the variants
            difference_runs = vcat(isempty(member_runs) ? [reference] : [member_runs[1]], compared_runs)
            save_figure(figures_dir, "jw_$(resolution)_maps_day$(map_day)", maps_figure(runs_shown, label.(runs_shown), difference_runs, reference, map_day))
        else
            @warn "Not all runs at $resolution reach day $map_day, no maps."
        end
    end

    isempty(comparisons) || save_figure(
        figures_dir, "jw_differences_surface_pressure",
        surface_pressure_figure(comparisons, sort(collect(keys(comparisons)), by = resolution_key); reference = variant_label(reference_variant), result_days)
    )
    summary_path = joinpath(figures_dir, "jw_summary.md")
    write(summary_path, take!(summary))
    println("  wrote $summary_path")
    return nothing
end

main(;
    results_dir = ARGUMENTS["results-dir"], figures_dir = ARGUMENTS["figures-dir"], reference_variant = ARGUMENTS["reference"],
    resolutions = filter(!isempty, split(ARGUMENTS["resolutions"], ',')),
    table_days = parse.(Int, split(ARGUMENTS["table-days"], ',')), map_day = ARGUMENTS["map-day"],
    result_days = ARGUMENTS["result-days"],
)
