#=
The figures of the Jablonowski-Williamson verification, for every resolution in `<results-dir>`
(a directory `jw_T<T>L<L>/` of `run.jl` results). Writes into `<figures-dir>`:

    jw_T<T>L<L>_differences.{png,pdf}   rms difference to the reference against time for surface pressure,
                                        lowest-layer vorticity and temperature, and the absolute difference
                                        of the global-mean surface pressure
    jw_T<T>L<L>_maps_day9.{png,pdf}     surface pressure, lowest-layer vorticity and the surface-pressure
                                        difference to the reference at day 9, one row per run

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/compare_jw.jl [--results-dir DIR] [--figures-dir DIR]

The reference is the unperturbed `cpu` run, its perturbed runs (`cpu_seed<N>`) are the noise floor and
every other unperturbed run is compared to it. Differences are taken on the native grid in Float64
(surface pressure = exp(log surface pressure) / 100 in hPa, vorticity divided by its scale), rms =
area-weighted root mean square.
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "Figures of the Jablonowski-Williamson runs, see the comment at the top of compare_jw.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "--results-dir"
    default = joinpath(@__DIR__, "results")
    "--figures-dir"
    default = joinpath(@__DIR__, "figures")
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

using SpeedyWeather, CairoMakie, Printf
include(joinpath(@__DIR__, "..", "common.jl"))
include(joinpath(@__DIR__, "..", "variants.jl"))    # the labels of the variants

const REFERENCE = "cpu"     # variant of the reference, its perturbed runs are the noise floor
const MAP_DAY = 9
const RESULT_DAYS = 9       # later days are shaded in the differences figure

const VARIABLES = (
    (field = "pressure", label = "Surface pressure", units = "hPa", convert = x -> exp.(x) ./ 100),
    (field = "vorticity", label = "Lowest-layer vorticity", units = "s⁻¹", convert = identity),
    (field = "temperature", label = "Lowest-layer temperature", units = "K", convert = identity),
)
const MASS_PANEL = (label = "Global-mean surface pressure", units = "hPa")

# categorical colours (the first three pass all-pairs CVD checks) and markers of the compared variants,
# in alphabetical order; perturbed reference runs in gray
const SLOT_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
const MARKERS = [:circle, :utriangle, :rect, :diamond, :dtriangle, :star5, :pentagon, :xcross]
const NOISE_COLOR = "#9c9c9c"
const INK, INK_SECONDARY, GRID_COLOR, SPINE_COLOR = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
const DIVERGING = cgrad(["#0e3d7e", "#257de0", "#9dc8f7", "#efefef", "#f5a3a3", "#ec4647", "#8f1d1e"])

set_theme!(
    Axis = (;
        xgridcolor = GRID_COLOR, ygridcolor = GRID_COLOR, titlecolor = INK,
        xlabelcolor = INK_SECONDARY, ylabelcolor = INK_SECONDARY, xticklabelcolor = INK_SECONDARY, yticklabelcolor = INK_SECONDARY,
        leftspinecolor = SPINE_COLOR, bottomspinecolor = SPINE_COLOR, topspinevisible = false, rightspinevisible = false,
    ),
)

# RUNS: (; meta, data) as read by `read_run`
function load_runs(directory)
    runs = [NamedTuple{(:meta, :data)}(read_run(joinpath(directory, file))) for file in sort(readdir(directory)) if endswith(file, ".json")]
    for run in runs
        run.meta["status"] == "complete" || @warn "$(run.meta["run"]) in $directory is $(run.meta["status"])."
    end
    return runs
end

variant(run) = run.meta["variant"]
seed(run) = run.meta["seed"]
days(run) = Float64.(run.meta["snapshots"]["days"])
field(run, variable) = variable.convert(field_of_run(run.meta, run.data, variable.field))
variant_label(name) = haskey(VARIANTS, name) ? VARIANTS[name].label : name
label(run) = get(run.meta, "variant_label", variant_label(variant(run))) * (seed(run) > 0 ? " perturbed" : "")

"""Per panel the difference of `run` to `reference` per day: the rms difference of every variable,
then the absolute difference of the global-mean surface pressure."""
function differences(reference, run, weights)
    rms = [[l2_area(column, weights) for column in eachcol(field(run, variable) .- field(reference, variable))] for variable in VARIABLES]
    global_mean(r) = [mean_area(column, weights) for column in eachcol(field(r, VARIABLES[1]))]
    return [rms..., abs.(global_mean(run) .- global_mean(reference))]
end

# DIFFERENCES FIGURE
positive(x) = [v > 0 ? v : NaN for v in x]     # zeros can't be shown on a log axis

function differences_figure(snapshot_days, members, compared, labels, perturbation)
    figure = Figure(size = (1600, 420), fontsize = 13)
    for (j, panel) in enumerate((VARIABLES..., MASS_PANEL))
        ylabel = panel === MASS_PANEL ? "|difference of the global mean| [$(panel.units)]" : "rms difference [$(panel.units)]"
        axis = Axis(figure[1, j]; yscale = log10, xlabel = "day", ylabel, title = panel.label, xticks = 0:3:30)
        vspan!(axis, [RESULT_DAYS + 0.5], [max(maximum(snapshot_days), RESULT_DAYS + 1)]; color = ("#f2f2f2", 1.0))
        if !isempty(members)
            member_values = reduce(hcat, [member[j] for member in members])
            lower, upper = positive(vec(minimum(member_values, dims = 2))), positive(vec(maximum(member_values, dims = 2)))
            valid = .!isnan.(lower) .& .!isnan.(upper)
            any(valid) && band!(axis, snapshot_days[valid], lower[valid], upper[valid]; color = (NOISE_COLOR, 0.35))
            foreach(member -> lines!(axis, snapshot_days, positive(member[j]); color = NOISE_COLOR, linewidth = 1), members)
        end
        for (i, run) in enumerate(compared)
            scatterlines!(
                axis, snapshot_days, positive(run[j]); color = SLOT_COLORS[i], linewidth = 2,
                marker = MARKERS[i], markersize = 9, strokecolor = :white, strokewidth = 1,
            )
        end
    end

    reference = variant_label(REFERENCE)
    elements = Any[
        [LineElement(color = SLOT_COLORS[i], linewidth = 2), MarkerElement(color = SLOT_COLORS[i], marker = MARKERS[i], markersize = 9, strokecolor = :white, strokewidth = 1)]
            for i in eachindex(compared)
    ]
    legend_labels = ["$compared_label − $reference" for compared_label in labels]
    if !isempty(members)
        push!(elements, [PolyElement(color = (NOISE_COLOR, 0.35)), LineElement(color = NOISE_COLOR, linewidth = 1)])
        push!(legend_labels, @sprintf("%s perturbed (rel. %.0e) − %s, %d seed%s", reference, perturbation, reference, length(members), length(members) == 1 ? "" : "s"))
    end
    Legend(figure[2, 1:4], elements, legend_labels; orientation = :horizontal, framevisible = false, labelcolor = INK_SECONDARY)
    return figure
end

# MAPS FIGURE, interpolated to a full Clenshaw-Curtis grid of the same nlat_half for plotting only
function to_lonlat(values::AbstractVector, meta; latitude_range = (20, 80))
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

"""One row per run of `runs`: its surface pressure and vorticity at the day of snapshot `index`, and
the surface-pressure difference of the matching run of `difference_runs` to `reference`."""
function maps_figure(runs, difference_runs, reference, index)
    rows = length(runs)
    figure = Figure(size = (1500, 230 * rows + 120), fontsize = 13)
    surface_pressure(run) = field(run, VARIABLES[1])[:, index]
    vorticity(run) = field(run, VARIABLES[2])[:, index] .* 1.0e5

    pressures = [to_lonlat(surface_pressure(run), run.meta) for run in runs]
    vorticities = [to_lonlat(vorticity(run), run.meta) for run in runs]
    pressure_differences = [to_lonlat(surface_pressure(run) .- surface_pressure(reference), run.meta) for run in difference_runs]

    pressure_deviation = maximum(maximum(abs, p[3] .- 1000) for p in pressures)
    pressure_limits = (1000 - pressure_deviation, 1000 + pressure_deviation)
    vorticity_limits = (-1, 1) .* maximum(maximum(abs, v[3]) for v in vorticities)
    difference_limits = symmetric_limits(reduce(vcat, [vec(d[3]) for d in pressure_differences]))

    local pressure_plot, vorticity_plot, difference_plot
    for i in 1:rows
        axis(column, title) = Axis(
            figure[i, column]; title, xticks = 0:60:360, yticks = 20:20:80, aspect = AxisAspect(3),
            xlabel = i == rows ? "longitude [°E]" : "", ylabel = "latitude [°N]",
        )
        axis1 = axis(1, "$(label(runs[i])): surface pressure")
        pressure_plot = heatmap!(axis1, pressures[i]...; colormap = DIVERGING, colorrange = pressure_limits)
        contour!(axis1, pressures[i]...; levels = 940:8:1024, color = (INK, 0.6), linewidth = 0.6)
        vorticity_plot = heatmap!(axis(2, "$(label(runs[i])): lowest-layer vorticity"), vorticities[i]...; colormap = DIVERGING, colorrange = vorticity_limits)
        difference_plot = heatmap!(
            axis(3, "$(label(difference_runs[i])) − $(label(reference)): surface pressure"), pressure_differences[i]...;
            colormap = DIVERGING, colorrange = difference_limits,
        )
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

function main(; results_dir, figures_dir)
    mkpath(figures_dir)
    directories = filter(d -> startswith(d, "jw_") && isdir(joinpath(results_dir, d)), readdir(results_dir))
    isempty(directories) && error("No jw_* results in $results_dir.")
    for directory in directories
        runs = load_runs(joinpath(results_dir, directory))
        references = filter(run -> variant(run) == REFERENCE && seed(run) == 0, runs)
        length(references) == 1 || (@warn "No reference run $REFERENCE in $directory, skipped."; continue)
        reference = only(references)
        members = filter(run -> variant(run) == REFERENCE && seed(run) > 0, runs)
        compared = sort(filter(run -> variant(run) != REFERENCE && seed(run) == 0, runs), by = variant)
        length(compared) > length(SLOT_COLORS) && error("More than $(length(SLOT_COLORS)) variants in $directory.")
        for run in vcat(members, compared)
            days(run) == days(reference) && run.meta["time_stepping"]["dt_millisec"] == reference.meta["time_stepping"]["dt_millisec"] ||
                error("$(run.meta["run"]) in $directory has other snapshot days or another Δt than the reference.")
        end

        weights = area_weights(reference.meta["resolution"]["grid"], reference.meta["resolution"]["nlat_half"])
        perturbation = isempty(members) ? NaN : members[1].meta["perturbation"]["relative_amplitude"]
        figure = differences_figure(
            days(reference), [differences(reference, run, weights) for run in members],
            [differences(reference, run, weights) for run in compared], label.(compared), perturbation,
        )
        save_figure(figures_dir, "$(directory)_differences", figure)

        index = findfirst(==(MAP_DAY), days(reference))
        isnothing(index) && (@warn "The runs in $directory don't reach day $MAP_DAY, no maps."; continue)
        # the reference's row shows a perturbed reference run in the difference column, the noise floor
        difference_runs = vcat(isempty(members) ? [reference] : [members[1]], compared)
        save_figure(figures_dir, "$(directory)_maps_day$(MAP_DAY)", maps_figure(vcat([reference], compared), difference_runs, reference, index))
    end
    return nothing
end

main(; results_dir = ARGUMENTS["results-dir"], figures_dir = ARGUMENTS["figures-dir"])
