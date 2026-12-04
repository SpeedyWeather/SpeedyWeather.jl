#=
Compare the spectral transform round trips of `run_transform.jl`: every results file found in
`<results-dir>` (of one dealiasing), against the CPU reference computed in every process.
There is no list of variants in here: every variant found is put in the tables and figures. Writes
into `<figures-dir>`:

    transform_summary.md                    runs, resolved transform settings, tables of the errors and
                                            their ratios to the CPU, K = 1 against the largest K, growth
                                            with truncation, failed or missing cases, checks
    transform_errors.csv                    every error (max over seeds and per seed) with its yardstick
    transform_errors_K<K>.{png,pdf}         relative l2 against truncation: round trip, one-way difference
                                            to the CPU, error against the Float64 CPU transform
    transform_errors_K<K>_max.{png,pdf}     the same in the max norm
    transform_breakdown_T<T>_K<K>.{png,pdf} relative error by degree, order and latitude ring with the
                                            band edges of the transforms

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/transform/compare_transform.jl \
        --results-dir DIR --figures-dir DIR

Yardsticks, all from the CPU reference in Float32 on the same input, same space and norm: its round trip
for the round trips and the one-way differences to the CPU (grid space for the round trip in grid space
and spectral → grid, spectral space for the others), its own error against the Float64 CPU transform for
the variants' errors against Float64. The ratio is a variant's error over its yardstick. Values are the
maximum over the seeds.
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "Compare the spectral transform round trips, see the comment at the top of compare_transform.jl.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "--results-dir"
    help = "the --results-dir of run_transform.jl"
    default = joinpath(@__DIR__, "results")
    "--figures-dir"
    default = joinpath(@__DIR__, "figures")
    "--dealiasing"
    help = "use only the results with this dealiasing, default: the only one found"
    arg_type = Float64
    default = 0.0
    "--breakdown-batches"
    help = "comma-separated batch sizes K of the breakdown figures, default: the largest found"
    default = ""
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

using SpeedyWeather, CairoMakie, Printf, Statistics, Dates
include(joinpath(@__DIR__, "..", "common.jl"))
include("transform_common.jl")
include(joinpath(@__DIR__, "..", "variants.jl"))      # only for the labels of the variants in the figures

"""The variant's `label` from the registry for figures, its name if it has none (or is not in the registry)."""
label_of(variant) = haskey(VARIANTS, variant) && hasproperty(VARIANTS[variant], :label) ? VARIANTS[variant].label : variant

# COLORS AND MARKERS as in compare_jw.jl: categorical slots in fixed order, assigned to the variants in
# alphabetical order; markers as a second encoding. The CPU reference is the neutral gray.
const SLOT_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
const MARKERS = [:circle, :utriangle, :rect, :diamond, :dtriangle, :star5, :pentagon, :xcross]
const REFERENCE_COLOR = "#7a7a7a"
const INK, INK_SECONDARY, GRID_COLOR = "#191919", "#666666", "#e7e7e7"

const DIAGNOSTIC_LABELS = Dict(
    "roundtrip_grid" => "round trip, grid", "roundtrip_spectral" => "round trip, spectral",
    "oneway_to_grid" => "one way → grid", "oneway_to_spectral" => "one way → spectral",
    "float64_to_grid" => "vs Float64 → grid", "float64_to_spectral" => "vs Float64 → spectral",
)
const DIAGNOSTIC_ORDER = [string(key) for key in keys(DIAGNOSTICS)]   # round trips, one way, vs Float64
const CPU_COMPARISONS = filter(d -> !startswith(d, "float64"), DIAGNOSTIC_ORDER)
const FLOAT64_COMPARISONS = filter(d -> startswith(d, "float64"), DIAGNOSTIC_ORDER)

"""The yardstick of every diagnostic, a diagnostic of the CPU reference: the error against Float64 of the
CPU for the errors against Float64, otherwise the CPU round trip in the same space."""
yardstick_of(diagnostic) = startswith(diagnostic, "float64") ? diagnostic :
    diagnostic_space(diagnostic) == :grid ? "roundtrip_grid" : "roundtrip_spectral"

# LOADING
"""The dealiasing a run asked for (runs before the option existed used the model default, 2)."""
run_dealiasing(meta) = Float64(get(meta, "dealiasing", 2.0))

"""All complete cases of the results files with `dealiasing` (0: the only one found): Dict (variant,
truncation, batch) => (; case, meta, file). A case found in several files is taken from the most recent
run (with a warning)."""
function load_cases(directory, dealiasing)
    isdir(directory) || error("No directory $directory: run run_transform.jl first.")
    files = filter(f -> endswith(f, ".json"), readdir(directory; join = true))
    metas = Dict{String, Dict{String, Any}}()
    for file in files
        meta = read_transform_results(file)
        get(meta, "kind", "") == TRANSFORM_KIND || continue
        metas[file] = meta
    end
    isempty(metas) && error("No results of run_transform.jl in $directory.")
    found = sort(unique(run_dealiasing.(values(metas))))
    if dealiasing == 0
        length(found) == 1 || error("Results with dealiasing $found in $directory: choose one with --dealiasing.")
        dealiasing = only(found)
    end
    filter!(((_, meta),) -> run_dealiasing(meta) == dealiasing, metas)
    isempty(metas) && error("No results with dealiasing $dealiasing in $directory (found: $found).")
    cases = Dict{Tuple{String, Int, Int}, Any}()
    for (file, meta) in sort!(collect(metas); by = ((_, meta),) -> meta["environment"]["date"])
        for case in meta["cases"]
            case["status"] == "complete" || continue
            key = (meta["variant"], case["truncation"], case["batch"])
            haskey(cases, key) && @warn "$key found in $(basename(cases[key].file)) and $(basename(file)), using the more recent $(basename(file))"
            cases[key] = (; case, meta, file)
        end
    end
    return metas, cases, dealiasing
end

truncation_settings(entry) = entry.meta["truncation_settings"][string(entry.case["truncation"])]

# VALUES (NaN where a diagnostic is missing, e.g. no Float64 reference in older results)
lookup(errors, diagnostic, norm) = Float64(get(get(errors, diagnostic, Dict()), norm, NaN))
value(entry, diagnostic, norm) = lookup(entry.case["max_over_seeds"], diagnostic, norm)
reference_value(entry, diagnostic, norm) = lookup(entry.case["reference_max_over_seeds"], yardstick_of(diagnostic), norm)
ratio(entry, diagnostic, norm) = value(entry, diagnostic, norm) / reference_value(entry, diagnostic, norm)

"""A diagnostic of the CPU reference at (truncation, batch) from any results file that has the case; all
files agree, as every process runs the same CPU code on the same input (see the checks)."""
function cpu_value(cases, truncation, batch, diagnostic, norm)
    values = [lookup(entry.case["reference_max_over_seeds"], diagnostic, norm) for ((_, t, k), entry) in cases if (t, k) == (truncation, batch)]
    return isempty(values) ? NaN : first(values)
end

"""Relative l2 error of the round trip in spectral space over the degrees l < RESOLVED_FRACTION ⋅ T only,
sqrt(Σ d_l²) / sqrt(Σ r_l²) from the per-degree breakdown, max over seeds. `key` = "breakdown" (the
variant) or "reference_breakdown" (the CPU reference). With dealiasing 2 the round trip of the
octahedral grid is not exact at the highest degrees (also in Float64); over these degrees it is."""
const RESOLVED_FRACTION = 0.8
function resolved_roundtrip(entry, key)
    nresolved = floor(Int, RESOLVED_FRACTION * entry.case["truncation"])     # bins 1..n = degrees 0..n-1
    return maximum(entry.case["per_seed"]) do seed
        breakdown = seed[key]["roundtrip_spectral"]["degree"]
        d, r = Float64.(breakdown["difference"][1:nresolved]), Float64.(breakdown["reference"][1:nresolved])
        sqrt(sum(abs2, d) / sum(abs2, r))
    end
end
function resolved_cpu(cases, truncation, batch)
    values = [resolved_roundtrip(entry, "reference_breakdown") for ((_, t, k), entry) in cases if (t, k) == (truncation, batch)]
    return isempty(values) ? NaN : first(values)
end

"""Slope of log(error) against log(truncation) by least squares: the power of the growth with truncation."""
function growth_power(truncations, errors)
    use = findall(e -> isfinite(e) && e > 0, errors)
    length(use) >= 2 || return NaN
    x, y = log.(Float64.(truncations[use])), log.(errors[use])
    return sum((x .- mean(x)) .* (y .- mean(y))) / sum(abs2, x .- mean(x))
end

# TABLE HELPERS
sci(x) = isnothing(x) || isnan(x) ? "–" : x == 0 ? "0" : @sprintf("%.2e", x)
fixed(x) = isnothing(x) || isnan(x) ? "–" : @sprintf("%.2f", x)
# ratios: two decimals, or two significant digits below 0.1
ratio_string(x) = isnothing(x) || isnan(x) ? "–" : abs(x) >= 0.1 || x == 0 ? @sprintf("%.2f", x) : string(round(x; sigdigits = 2))
markdown_row(cells) = "| " * join(cells, " | ") * " |"
markdown_table(header, rows) = join([markdown_row(header), markdown_row(fill("---", length(header))), markdown_row.(rows)...], "\n")

function versions_summary(meta)
    packages = meta["software"]["packages"]
    keys_shown = filter(key -> haskey(packages, key), ["SpeedyWeather", "SpeedyTransforms", "CUDA", "Reactant", "Reactant_jll"])
    return "Julia $(meta["software"]["julia"]); " * join(["$key $(packages[key])" for key in keys_shown], ", ")
end

"""Table of the CPU reference's `cpu_diagnostics` and every variant's `diagnostics` with their ratios,
one row per truncation."""
function errors_table(cases, compared, truncations, K, norm, cpu_diagnostics, diagnostics)
    header = ["truncation"; ["CPU $(DIAGNOSTIC_LABELS[d])" for d in cpu_diagnostics]]
    for variant in compared, diagnostic in diagnostics
        push!(header, "$variant $(DIAGNOSTIC_LABELS[diagnostic]) (ratio)")
    end
    rows = []
    for T in truncations
        row = [string(T); [sci(cpu_value(cases, T, K, d, norm)) for d in cpu_diagnostics]]
        for variant in compared, diagnostic in diagnostics
            entry = get(cases, (variant, T, K), nothing)
            push!(row, isnothing(entry) ? "–" : "$(sci(value(entry, diagnostic, norm))) ($(ratio_string(ratio(entry, diagnostic, norm))))")
        end
        push!(rows, row)
    end
    return markdown_table(header, rows)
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

function save_figure(figures_dir, basename, figure)
    for extension in ("png", "pdf")
        save(joinpath(figures_dir, "$basename.$extension"), figure; px_per_unit = 2)
    end
    println("  wrote $(joinpath(figures_dir, basename)).{png,pdf}")
    return nothing
end

"""Errors against truncation for batch `K` in `norm`, one panel per group of diagnostics, solid in grid
space (spectral → grid), dashed in spectral space (grid → spectral), the CPU reference in gray: (1) the
round trips, (2) the one-way differences to the CPU with the CPU round trip as the yardstick, (3) the
errors against the Float64 CPU transform, with the CPU's own (if the results have them)."""
function errors_figure(cases, variants, truncations, K, norm, style, dealiasing)
    norm_label = norm == "l2" ? "relative l2" : "relative max"
    has_float64 = any(isfinite(cpu_value(cases, T, K, "float64_to_grid", norm)) for T in truncations)
    panels = [
        (title = "Round trip", ylabel = "$norm_label error", grid = "roundtrip_grid", spectral = "roundtrip_spectral",
            cpu_grid = "roundtrip_grid", cpu_spectral = "roundtrip_spectral"),
        (title = "One way: difference to the CPU", ylabel = "$norm_label difference", grid = "oneway_to_grid", spectral = "oneway_to_spectral",
            cpu_grid = "roundtrip_grid", cpu_spectral = "roundtrip_spectral"),
    ]
    has_float64 && push!(
        panels, (
            title = "Error against the CPU in Float64", ylabel = "$norm_label error", grid = "float64_to_grid", spectral = "float64_to_spectral",
            cpu_grid = "float64_to_grid", cpu_spectral = "float64_to_spectral",
        )
    )
    figure = Figure(size = (530 * length(panels), 480), fontsize = 13)
    xticks = (truncations, string.(truncations))
    axes = [
        style_axis!(Axis(figure[1, i]; xscale = log10, yscale = log10, xticks, xlabel = "spectral truncation", panel.title, ylabel = i == 1 ? panel.ylabel : ""))
            for (i, panel) in enumerate(panels)
    ]
    line_kwargs = (linewidth = 2, markersize = 9, strokecolor = :white, strokewidth = 1)
    for (axis, panel) in zip(axes, panels)
        # the CPU reference: its round trip (the yardstick of panels 1 and 2) or its error against Float64
        for (diagnostic, linestyle) in ((panel.cpu_grid, :solid), (panel.cpu_spectral, :dash))
            values = [cpu_value(cases, T, K, diagnostic, norm) for T in truncations]
            scatterlines!(axis, truncations, positive(values); color = REFERENCE_COLOR, linestyle, linewidth = 3, marker = :circle, markersize = 8)
        end
        for variant in variants
            (; color, marker) = style[variant]
            available = [T for T in truncations if haskey(cases, (variant, T, K))]
            isempty(available) && continue
            for (diagnostic, linestyle) in ((panel.grid, :solid), (panel.spectral, :dash))
                values = [value(cases[(variant, T, K)], diagnostic, norm) for T in available]
                scatterlines!(axis, available, positive(values); color, marker, linestyle, line_kwargs...)
            end
        end
    end
    linkyaxes!(axes...)
    elements = Any[[LineElement(color = REFERENCE_COLOR, linewidth = 3), MarkerElement(color = REFERENCE_COLOR, marker = :circle, markersize = 8)]]
    labels = ["CPU reference (Float32)"]
    for variant in variants
        (; color, marker) = style[variant]
        push!(elements, [LineElement(; color, linewidth = 2), MarkerElement(; color, marker, markersize = 9, strokecolor = :white, strokewidth = 1)])
        push!(labels, label_of(variant))
    end
    push!(elements, LineElement(color = INK_SECONDARY, linewidth = 2), LineElement(color = INK_SECONDARY, linewidth = 2, linestyle = :dash))
    push!(labels, "grid space (spectral → grid)", "spectral space (grid → spectral)")
    Legend(figure[2, 1:length(panels)], elements, labels; orientation = :horizontal, framevisible = false, labelcolor = INK_SECONDARY)
    Label(
        figure[0, 1:length(panels)], "Spectral transform in Float32, octahedral Gaussian grid, dealiasing $(dealiasing_string(dealiasing)), $K field$(K == 1 ? "" : "s") at once: max over seeds";
        fontsize = 15, color = INK, halign = :left
    )
    return figure
end

dealiasing_string(dealiasing) = isinteger(dealiasing) ? string(Int(dealiasing)) : string(dealiasing)

"""Relative error within every bin (difference / reference of the breakdown), max over the seeds; NaN
where the reference is zero (e.g. the extra degree)."""
function binned_relative(per_seed, key, diagnostic, binning)
    curves = map(per_seed) do seed
        haskey(seed[key], diagnostic) || return Float64[]
        breakdown = seed[key][diagnostic][binning]
        d, r = Float64.(breakdown["difference"]), Float64.(breakdown["reference"])
        [ri > 0 ? di / ri : NaN for (di, ri) in zip(d, r)]
    end
    any(isempty, curves) && return Float64[]
    return [maximum(curve[i] for curve in curves) for i in eachindex(first(curves))]
end

"""Breakdown at truncation T and batch K: relative error by degree, by order and by latitude ring, for
the round trips, the one-way differences to the CPU and the errors against Float64 (if present), the CPU
reference in gray, with the band edges of the transforms (Legendre bands: orders, truncated-DFT bands:
rings)."""
function breakdown_figure(cases, variants, T, K, style, dealiasing)
    entries = [(variant, cases[(variant, T, K)]) for variant in variants if haskey(cases, (variant, T, K))]
    isempty(entries) && return nothing
    first_entry = last(first(entries))
    settings = truncation_settings(first_entry)
    latitudes = Float64.(settings["ring_latitudes"])
    nlat = length(latitudes)
    columns = (
        (binning = "degree", xlabel = "degree l", spectral = true),
        (binning = "order", xlabel = "order m", spectral = true),
        (binning = "ring", xlabel = "latitude [˚N]", spectral = false),
    )
    rows = [
        (title = "round trip", grid = "roundtrip_grid", spectral = "roundtrip_spectral", cpu = true),
        (title = "one way, difference to the CPU", grid = "oneway_to_grid", spectral = "oneway_to_spectral", cpu = false),
    ]
    haskey(first(first_entry.case["per_seed"])["breakdown"], "float64_to_grid") &&
        push!(rows, (title = "error against the CPU in Float64", grid = "float64_to_grid", spectral = "float64_to_spectral", cpu = true))
    figure = Figure(size = (1500, 340 * length(rows) + 60), fontsize = 12)
    axes = Matrix{Any}(undef, length(rows), 3)
    for (i, row) in enumerate(rows), (j, column) in enumerate(columns)
        diagnostic = column.spectral ? row.spectral : row.grid
        axis = style_axis!(
            Axis(
                figure[i, j]; yscale = log10, xlabel = column.xlabel, ylabel = j == 1 ? "relative error within the bin" : "",
                title = "$(row.title) ($(column.spectral ? "spectral" : "grid") space), by $(column.binning)",
            )
        )
        axes[i, j] = axis
        x(n) = column.binning == "ring" ? latitudes : collect(0:(n - 1))
        if row.cpu          # the CPU reference, from the first entry (identical in all, see the checks)
            curve = binned_relative(first_entry.case["per_seed"], "reference_breakdown", diagnostic, column.binning)
            isempty(curve) || lines!(axis, x(length(curve)), positive(curve); color = REFERENCE_COLOR, linewidth = 2.5)
        end
        for (variant, entry) in entries
            curve = binned_relative(entry.case["per_seed"], "breakdown", diagnostic, column.binning)
            (isempty(curve) || all(c -> c == 0 || isnan(c), curve)) && continue
            lines!(axis, x(length(curve)), positive(curve); color = style[variant].color, linewidth = 1.5)
        end
        # band edges of every variant's transform: the first order or ring of every band but the first
        for (variant, entry) in entries
            bands = truncation_settings(entry)["bands"]
            if column.binning == "order"
                edges = [band["orders"][1] - 0.5 for band in get(bands, "legendre_bands", [])][2:end]
                isempty(edges) || vlines!(axis, edges; color = (style[variant].color, 0.6), linestyle = :dot, linewidth = 1.5)
            elseif column.binning == "ring"
                rings = [band["rings"][1] for band in get(bands, "dft_bands", [])][2:end]
                # ring r of one hemisphere: northern ring r and southern ring nlat + 1 - r
                edges = vcat([latitudes[r] for r in rings], [latitudes[nlat + 1 - r] for r in rings])
                isempty(edges) || vlines!(axis, edges; color = (style[variant].color, 0.6), linestyle = :dot, linewidth = 1.5)
            end
        end
    end
    for j in 1:3
        linkyaxes!(axes[:, j]...)
    end
    elements = Any[LineElement(color = REFERENCE_COLOR, linewidth = 2.5)]
    labels = ["CPU reference (Float32)"]
    for (variant, _) in entries
        push!(elements, LineElement(color = style[variant].color, linewidth = 1.5))
        push!(labels, label_of(variant))
    end
    push!(elements, LineElement(color = INK_SECONDARY, linestyle = :dot, linewidth = 1.5))
    push!(labels, "band edges (Legendre: orders, truncated DFT: rings)")
    Legend(figure[length(rows) + 1, 1:3], elements, labels; orientation = :horizontal, framevisible = false, labelcolor = INK_SECONDARY)
    Label(
        figure[0, 1:3], "Spectral transform T$T, Float32, dealiasing $(dealiasing_string(dealiasing)), $K field$(K == 1 ? "" : "s"): error by scale and latitude, max over seeds";
        fontsize = 15, color = INK, halign = :left
    )
    return figure
end

# MAIN
function main(; results_dir, figures_dir, dealiasing, breakdown_batches)
    mkpath(figures_dir)
    metas, cases, dealiasing = load_cases(results_dir, dealiasing)
    reference_names = unique(meta["reference"] for meta in values(metas))
    length(reference_names) == 1 || error("Results with different references: $reference_names.")
    reference_name = only(reference_names)
    variants = sort(unique(variant for (variant, _, _) in keys(cases)))
    compared = filter(!=(reference_name), variants)       # the reference variant itself equals the yardstick
    truncations = sort(unique(T for (_, T, _) in keys(cases)))
    batches = sort(unique(K for (_, _, K) in keys(cases)))
    length(compared) > length(SLOT_COLORS) && error("More than $(length(SLOT_COLORS)) variants: fold or facet them.")
    style = Dict(v => (; color = SLOT_COLORS[i], marker = MARKERS[i]) for (i, v) in enumerate(compared))
    has_float64 = any(isfinite(value(entry, "float64_to_grid", "l2")) for entry in values(cases))

    summary = IOBuffer()
    println(summary, "# Spectral transform round trips across backends\n")
    println(summary, "Generated $(Dates.format(now(), "yyyy-mm-dd HH:MM")) by `compare_transform.jl` from `$(results_dir)`.")
    println(summary, "Float32 on the octahedral Gaussian grid of `SpectralGrid(; truncation, dealiasing = $(dealiasing_string(dealiasing)))`. Every value is the maximum over the seeds. ")
    println(summary, "CPU reference: `$reference_name` in Float32, computed in every process on the same input$(has_float64 ? ", and the same transform in Float64 on the CPU" : ""). ")
    println(summary, "Ratio = error / yardstick in the same space and norm. Yardstick: the CPU round trip for the round trips and the one-way differences$(has_float64 ? ", the CPU's own error against Float64 for the errors against Float64" : "").\n")

    # RUNS
    println(summary, "## Runs\n")
    rows = []
    for (file, meta) in sort!(collect(metas); by = ((_, meta),) -> (meta["variant"], meta["environment"]["date"]))
        failed = count(case -> case["status"] != "complete", meta["cases"])
        git = meta["software"]["git"]
        push!(
            rows, [
                "`$(basename(file))`", meta["variant"], meta["device"], versions_summary(meta),
                "$(first(git["commit"], 9)) ($(git["branch"]))$(isempty(git["modified_tracked_files"]) ? "" : ", modified: " * join(git["modified_tracked_files"], "; "))",
                "$(meta["environment"]["hostname"]), $(meta["environment"]["julia_threads"]) threads, job $(meta["environment"]["slurm_job_id"])",
                meta["status"] * (failed > 0 ? " ($failed failed)" : ""),
            ]
        )
    end
    println(summary, markdown_table(["file", "variant", "device", "versions", "commit", "host", "status"], rows), "\n")

    # TRANSFORM SETTINGS as resolved, per variant and truncation
    println(summary, "## Transform settings as constructed\n")
    println(summary, "Read from the constructed `SpectralTransform`. Planned batches: K with a pre-planned batched FFT before the first transform (– = no FFT plans); planned on use: K planned during the run.\n")
    rows = []
    for variant in variants, T in truncations
        entries = [cases[(variant, T, K)] for K in batches if haskey(cases, (variant, T, K))]
        isempty(entries) && continue
        settings = truncation_settings(first(entries))
        transform = settings["transform"]
        planned = first(entries).case["planned_batches_before"]
        after = reduce(union, [something(entry.case["planned_batches_after"], Int[]) for entry in entries])
        on_use = isnothing(planned) ? Int[] : setdiff(after, planned)
        push!(
            rows, [
                variant, "T$T", "$(settings["grid"]) nlat_half = $(settings["nlat_half"])", string(transform["legendre_bands"]),
                string(transform["dft_bands"]), string(transform["full_precision"]), string(transform["gpu_graphs"]),
                isnothing(planned) ? "–" : join(planned, ", "), isempty(on_use) ? "" : join(on_use, ", "),
            ]
        )
    end
    println(summary, markdown_table(["variant", "truncation", "grid", "legendre_bands", "dft_bands", "full_precision", "gpu_graphs", "planned batches", "planned on use"], rows), "\n")

    # ERRORS
    for K in reverse(batches), norm in ("l2", "max")
        println(summary, "## Round trip and difference to the CPU, K = $K, relative $norm norm\n")
        println(summary, errors_table(cases, compared, truncations, K, norm, ["roundtrip_grid", "roundtrip_spectral"], CPU_COMPARISONS), "\n")
        if has_float64
            println(summary, "## Error against the CPU in Float64, K = $K, relative $norm norm\n")
            println(summary, errors_table(cases, compared, truncations, K, norm, FLOAT64_COMPARISONS, FLOAT64_COMPARISONS), "\n")
        end
    end

    # ROUND TRIP OVER THE LOWER DEGREES
    println(summary, "## Round trip over the degrees l < $(RESOLVED_FRACTION) T\n")
    println(summary, "Derived from the stored per-degree breakdown: relative l2 in spectral space over these degrees, max over seeds, ratio to the CPU reference over the same degrees. With dealiasing 2 the round trip of the octahedral grid is not exact at the highest degrees (also in Float64) and this is where it is rounding; with dealiasing 3 it hardly differs from the round trip over all degrees.\n")
    for K in reverse(batches)
        header = ["truncation", "CPU reference"]
        append!(header, ["$variant (ratio)" for variant in compared])
        rows = []
        for T in truncations
            row = [string(T), sci(resolved_cpu(cases, T, K))]
            for variant in compared
                entry = get(cases, (variant, T, K), nothing)
                push!(row, isnothing(entry) ? "–" : "$(sci(resolved_roundtrip(entry, "breakdown"))) ($(ratio_string(resolved_roundtrip(entry, "breakdown") / resolved_cpu(cases, T, K))))")
            end
            push!(rows, row)
        end
        println(summary, "K = $K:\n")
        println(summary, markdown_table(header, rows), "\n")
    end

    # GROWTH WITH TRUNCATION
    diagnostics = has_float64 ? DIAGNOSTIC_ORDER : CPU_COMPARISONS
    cpu_diagnostics = has_float64 ? ["roundtrip_grid", "roundtrip_spectral", FLOAT64_COMPARISONS...] : ["roundtrip_grid", "roundtrip_spectral"]
    println(summary, "## Growth with truncation\n")
    println(summary, "Power p of a least-squares fit error ∝ truncation^p (relative l2), for the CPU reference over the same truncations as the variant.\n")
    rows = []
    for K in reverse(batches), variant in compared
        available = [T for T in truncations if haskey(cases, (variant, T, K))]
        powers = [fixed(growth_power(available, [value(cases[(variant, T, K)], d, "l2") for T in available])) for d in diagnostics]
        cpu_powers = [fixed(growth_power(available, [cpu_value(cases, T, K, d, "l2") for T in available])) for d in cpu_diagnostics]
        push!(rows, [variant, string(K), isempty(available) ? "–" : "$(first(available))–$(last(available))", cpu_powers..., powers...])
    end
    header = ["variant", "K", "truncations", ["CPU $(DIAGNOSTIC_LABELS[d])" for d in cpu_diagnostics]..., [DIAGNOSTIC_LABELS[d] for d in diagnostics]...]
    println(summary, markdown_table(header, rows), "\n")

    # K = 1 AGAINST THE LARGEST K
    if length(batches) > 1
        K1, Kmax = first(batches), last(batches)
        println(summary, "## K = $K1 against K = $Kmax\n")
        println(summary, "Ratio of the relative l2 error with K = $K1 to that with K = $Kmax (same truncation, seeds and input generation, different fields).\n")
        header = ["truncation"; ["CPU $(DIAGNOSTIC_LABELS[d])" for d in cpu_diagnostics]]
        for variant in compared, diagnostic in diagnostics
            push!(header, "$variant $(DIAGNOSTIC_LABELS[diagnostic])")
        end
        rows = []
        for T in truncations
            row = [string(T); [fixed(cpu_value(cases, T, K1, d, "l2") / cpu_value(cases, T, Kmax, d, "l2")) for d in cpu_diagnostics]]
            for variant in compared, diagnostic in diagnostics
                a, b = get(cases, (variant, T, K1), nothing), get(cases, (variant, T, Kmax), nothing)
                push!(row, isnothing(a) || isnothing(b) ? "–" : fixed(value(a, diagnostic, "l2") / value(b, diagnostic, "l2")))
            end
            push!(rows, row)
        end
        println(summary, markdown_table(header, rows), "\n")
    end

    # FAILED AND MISSING CASES
    println(summary, "## Failed or missing cases\n")
    lines = String[]
    for (file, meta) in metas
        for (T, settings) in meta["truncation_settings"]
            settings["status"] == "complete" || push!(lines, "- $(meta["variant"]) T$T ($(basename(file))): $(settings["status"]): $(first(get(settings, "error", ""), 300))")
        end
        for case in meta["cases"]
            case["status"] == "complete" || push!(lines, "- $(meta["variant"]) T$(case["truncation"]) K = $(case["batch"]) ($(basename(file))): $(case["status"]): $(first(get(case, "error", ""), 300))")
        end
    end
    for variant in variants, T in truncations, K in batches
        haskey(cases, (variant, T, K)) || push!(lines, "- $variant T$T K = $K: no complete result")
    end
    println(summary, isempty(lines) ? "None.\n" : join(unique(lines), "\n") * "\n")

    # CHECKS: identical input, CPU reference and Float64 reference in every process
    println(summary, "## Checks\n")
    checks = String[]
    for T in truncations, K in batches
        entries = [entry for ((_, t, k), entry) in cases if (t, k) == (T, K)]
        isempty(entries) && continue
        for key in ("input", "reference_grid", "reference_spectral", "float64_grid", "float64_spectral")
            sums = unique([[get(seed["checksums"], key, "") for seed in entry.case["per_seed"]] for entry in entries])
            length(sums) == 1 || push!(checks, "- T$T K = $K: the $key differs between processes: $sums")
        end
        if haskey(cases, (reference_name, T, K))
            entry = cases[(reference_name, T, K)]
            zero_oneway = all(value(entry, d, n) == 0 for d in ("oneway_to_grid", "oneway_to_spectral"), n in ("l2", "max"))
            zero_oneway || push!(checks, "- T$T K = $K: the $reference_name variant differs from the $reference_name reference in the same process")
        end
    end
    println(
        summary, isempty(checks) ?
            "Input, CPU reference output$(has_float64 ? ", Float64 reference output" : "") and checksums identical in all processes; the `$reference_name` variant reproduces the reference bitwise.\n" :
            join(checks, "\n") * "\n"
    )

    summary_path = joinpath(figures_dir, "transform_summary.md")
    write(summary_path, String(take!(summary)))
    println("  wrote $summary_path")

    # CSV
    csv_path = joinpath(figures_dir, "transform_errors.csv")
    open(csv_path, "w") do io
        println(io, "variant,truncation,batch,dealiasing,diagnostic,norm,error_max_over_seeds,yardstick_diagnostic,yardstick_max_over_seeds,ratio,errors_per_seed,file")
        for ((variant, T, K), entry) in sort!(collect(cases); by = first), diagnostic in diagnostics, norm in ("l2", "max")
            per_seed = join([@sprintf("%.6e", lookup(seed["errors"], diagnostic, norm)) for seed in entry.case["per_seed"]], ";")
            @printf(
                io, "%s,%d,%d,%g,%s,%s,%.6e,%s,%.6e,%.4f,%s,%s\n", variant, T, K, dealiasing, diagnostic, norm, value(entry, diagnostic, norm),
                yardstick_of(diagnostic), reference_value(entry, diagnostic, norm), ratio(entry, diagnostic, norm), per_seed, basename(entry.file)
            )
        end
        # the CPU reference itself
        for T in truncations, K in batches, diagnostic in cpu_diagnostics, norm in ("l2", "max")
            @printf(io, "%s (CPU reference),%d,%d,%g,%s,%s,%.6e,,,,,\n", reference_name, T, K, dealiasing, diagnostic, norm, cpu_value(cases, T, K, diagnostic, norm))
        end
    end
    println("  wrote $csv_path")

    # FIGURES
    for K in batches
        save_figure(figures_dir, "transform_errors_K$K", errors_figure(cases, compared, truncations, K, "l2", style, dealiasing))
        save_figure(figures_dir, "transform_errors_K$(K)_max", errors_figure(cases, compared, truncations, K, "max", style, dealiasing))
    end
    for K in (isempty(breakdown_batches) ? [last(batches)] : breakdown_batches), T in truncations
        figure = breakdown_figure(cases, compared, T, K, style, dealiasing)
        isnothing(figure) || save_figure(figures_dir, "transform_breakdown_T$(T)_K$K", figure)
    end
    return nothing
end

main(;
    results_dir = ARGUMENTS["results-dir"], figures_dir = ARGUMENTS["figures-dir"], dealiasing = ARGUMENTS["dealiasing"],
    breakdown_batches = parse.(Int, split(ARGUMENTS["breakdown-batches"], ','; keepempty = false)),
)
