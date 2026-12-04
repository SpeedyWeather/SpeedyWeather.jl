#=
Where does a run's difference to the reference sit? For one snapshot and one field, prints for
every run in a results directory of `run.jl` (all but the reference):

- the area-weighted rms of the difference, in total and per latitude band,
- the share of the difference's power per band of spherical-harmonic degree l (in fractions of
  the truncation T) and per band of zonal order m (m = 0 is the zonal mean).

The difference is transformed to spectral space with a Float64 SpectralTransform on the CPU.

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/analysis/difference_structure.jl \
        SpeedyWeather/verification/jw/results/jw_T256L24 --day 1 --field vorticity
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "Structure of the differences to the reference run, see the comment at the top.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "directory"
    help = "results directory of one case and resolution, e.g. results/jw_T256L24"
    required = true
    "--day"
    help = "day of the snapshot"
    arg_type = Float64
    default = 1.0
    "--field"
    help = "a field stored in the results files, e.g. pressure, vorticity, temperature"
    default = "vorticity"
    "--reference"
    help = "the run to compare against"
    default = "cpu"
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

using SpeedyWeather, Printf
include(joinpath(@__DIR__, "..", "..", "common.jl"))

"""Share of the power of `coeffs` (a LowerTriangularMatrix) per band of degrees and per band of
orders. Orders m > 0 count twice (the coefficient of -m is the complex conjugate)."""
function power_shares(coeffs, truncation)
    lmax, mmax = size(coeffs, 1; as = Matrix), size(coeffs, 2; as = Matrix)
    power_degree, power_order = zeros(lmax), zeros(mmax)
    for m in 1:mmax, l in m:lmax
        power = abs2(coeffs[l, m]) * (m == 1 ? 1 : 2)
        power_degree[l] += power        # index l is degree l - 1
        power_order[m] += power         # index m is order m - 1
    end
    total = sum(power_degree)
    # degree bands as fractions of the truncation, e.g. 0-7, 8-31, 32-127, 128-191, 192-255 at T256
    edges = round.(Int, truncation .* (0, 1 / 32, 1 / 8, 1 / 2, 3 / 4)) .+ 1      # first index of each band
    degree_bands = [(edges[k], k < length(edges) ? edges[k + 1] - 1 : lmax) for k in eachindex(edges)]
    degree_text = join(
        [@sprintf("l %d-%d: %.0f%%", first - 1, last - 1, 100 * sum(power_degree[first:last]) / total) for (first, last) in degree_bands if first <= last], ", "
    )
    order_text = @sprintf(
        "m = 0: %.0f%%, m 1-8: %.0f%%, m > 8: %.0f%%",
        100 * power_order[1] / total, 100 * sum(power_order[2:min(9, mmax)]) / total, 100 * sum(power_order[min(10, mmax + 1):end]) / total,
    )
    return degree_text, order_text
end

function main(; directory, day, field_name, reference_name)
    runs = Dict(splitext(file)[1] => read_run(joinpath(directory, file)) for file in readdir(directory) if endswith(file, ".json"))
    haskey(runs, reference_name) || error("No run $reference_name in $directory.")
    reference_meta = runs[reference_name][1]
    resolution = reference_meta["resolution"]
    snapshot = findfirst(d -> isapprox(d, day), reference_meta["snapshots"]["days"])
    isnothing(snapshot) && error("No snapshot at day $day.")
    field(name) = field_of_run(runs[name]..., field_name)[:, snapshot]
    reference = field(reference_name)

    grid = getfield(RingGrids, Symbol(resolution["grid"]))(resolution["nlat_half"])
    weights = area_weights(resolution["grid"], resolution["nlat_half"])
    latitudes = RingGrids.get_latd(grid)
    rings = collect(RingGrids.eachring(grid))
    latitude_bands = ((0, 30), (30, 60), (60, 80), (80, 90))

    # Float64 transform on the same grid to decompose the difference
    spectral_grid = SpectralGrid(NF = Float64, truncation = resolution["truncation"], nlayers = 1)
    spectral_grid.grid.nlat_half == resolution["nlat_half"] || error("The default grid at T$(resolution["truncation"]) is not the grid of the results.")
    transform_float64 = SpectralTransform(spectral_grid)

    @printf("%s at day %g, %s: area-weighted rms of the reference field %.3e\n", field_name, day, basename(normpath(directory)), l2_area(reference, weights))
    # the perturbed reference runs (the noise floor) first, then the other runs
    others = sort(filter(!=(reference_name), collect(keys(runs))), by = name -> (!startswith(name, reference_name), name))
    for name in others
        difference = field(name) .- reference
        band_text = join(
            [
                begin
                        points = reduce(vcat, [collect(rings[j]) for j in eachindex(rings) if low <= abs(latitudes[j]) <= high])
                        @sprintf("|lat| %d-%d: %.2e", low, high, l2_area(difference[points], weights[points]))
                    end for (low, high) in latitude_bands
            ], ", "
        )
        difference_field = zeros(Float64, spectral_grid.grid)
        difference_field.data .= difference
        degree_text, order_text = power_shares(transform(difference_field, transform_float64), resolution["truncation"])
        @printf("  %-14s rms %.2e | %s\n", name, l2_area(difference, weights), band_text)
        @printf("  %-14s power by degree: %s\n", "", degree_text)
        @printf("  %-14s power by order:  %s\n", "", order_text)
    end
    return nothing
end

main(; directory = ARGUMENTS["directory"], day = ARGUMENTS["day"], field_name = ARGUMENTS["field"], reference_name = ARGUMENTS["reference"])
