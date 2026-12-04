# Shared by `run_transform.jl` (measuring) and `compare_transform.jl` (reading): the input of the
# transform round trips, the norms and their breakdowns, the transform settings that are recorded,
# the results file. Nothing in here is variant-specific, see `variants.jl` for that. Needs
# `common.jl` (metadata helpers) to be included before.
#
# RESULTS FILE. One run of `run_transform.jl` writes `<results-dir>/<name>.json` (`<name>` defaults to
# the variant name, `<results-dir>` to `results/` next to the scripts). It holds the metadata of the run and one entry per truncation and
# batch size (a "case") with the errors of every seed and their maximum over seeds. Written with
# `allow_inf = true` (a non-finite error is written as NaN or Infinity), read it with the same.

import CRC32c

const TRANSFORM_KIND = "transform_roundtrip"

# THE DIAGNOSTICS. Each compares an output of the variant with a target, in the space of the output:
const DIAGNOSTICS = (
    roundtrip_grid = "round trip in grid space: spectral → grid → spectral → grid against the first spectral → grid, same backend",
    roundtrip_spectral = "round trip in spectral space: spectral → grid → spectral against the input, same backend",
    oneway_to_grid = "one way spectral → grid: the backend's output against the CPU reference's, same input",
    oneway_to_spectral = "one way grid → spectral: the backend's output against the CPU reference's, same input (the reference's spectral → grid output)",
    float64_to_grid = "error of spectral → grid: the backend's output against the CPU transform in Float64, same input",
    float64_to_spectral = "error of grid → spectral: the backend's output against the CPU transform in Float64, same input (the reference's spectral → grid output)",
)
# computed for the CPU reference too, in every process: its round trip is the yardstick of the round trips and
# one-way differences, its error against Float64 that of the errors against Float64
const REFERENCE_DIAGNOSTICS = (:roundtrip_grid, :roundtrip_spectral, :float64_to_grid, :float64_to_spectral)
diagnostic_space(name) = endswith(string(name), "grid") ? :grid : :spectral

# HARMONICS. Degree l and order m (0-based) of every coefficient in the storage order of a
# `LowerTriangularArray` (column-major lower triangle: m = 0..mmax-1, l = m..lmax-1)
function harmonic_degrees_orders(lmax::Integer, mmax::Integer)
    degrees, orders = Int[], Int[]
    for m in 1:mmax, l in m:lmax
        push!(degrees, l - 1)
        push!(orders, m - 1)
    end
    return degrees, orders
end

"""Weights of the coefficients for the l2 norm in spectral space: 1 for order m = 0 and 2 for m > 0,
which represent the orders ±m of a real field. With them the spectral l2 norm equals the area-weighted
l2 norm on the grid (Parseval), so the round-trip errors in both spaces are comparable."""
spectral_weights(orders) = [m == 0 ? 1.0 : 2.0 for m in orders]

"""Area weight (solid angle) and ring index of every grid point of `grid` (a CPU grid)."""
function grid_weights_rings(grid)
    solid_angles = RingGrids.get_solid_angles(grid)
    npoints = RingGrids.get_npoints(grid)
    weights, rings = zeros(Float64, npoints), zeros(Int, npoints)
    for (j, ring) in enumerate(RingGrids.eachring(grid))
        weights[ring] .= solid_angles[j]
        rings[ring] .= j
    end
    return weights, rings
end

"""Everything the norms need for one truncation, from the CPU reference's spectral grid: weights
of the rows of the data (grid points or harmonics) and the bins of the breakdowns."""
function norm_setup(spectral_grid)
    (; lmax, mmax) = spectral_grid.spectrum
    degrees, orders = harmonic_degrees_orders(lmax, mmax)
    grid_weights, rings = grid_weights_rings(spectral_grid.grid)
    return (;
        grid = (; weights = grid_weights, bins = (; ring = (rings, RingGrids.get_nlat(spectral_grid.grid)))),
        spectral = (;
            weights = spectral_weights(orders),
            bins = (; degree = (degrees .+ 1, lmax), order = (orders .+ 1, mmax)),
        ),
    )
end

"""
    relative_differences(a, b, setup) -> Dict

Differences of `a` (an output) to `b` (its target), host arrays with rows = grid points or harmonics
and columns = the K fields, accumulated in Float64 (no Float64 copies of the arrays):

- `l2`: sqrt(Σ w|a-b|² / Σ w|b|²) over all rows and columns, weights `w` per row (area weights on
  the grid, 1 or 2 per harmonic in spectral space, see `spectral_weights`),
- `max`: max|a-b| / max|b| over all rows and columns (complex modulus in spectral space),
- per binning (ring, or degree and order): per bin `difference` = sqrt(Σ_bin w|a-b|²) and
  `reference` = sqrt(Σ_bin w|b|²), both divided by sqrt(Σ w|b|²). `difference` is the bin's share of
  the l2 error (their squares add up to l2²), `difference / reference` the relative error within the
  bin. Float32, to keep the files small.
"""
function relative_differences(a::AbstractMatrix, b::AbstractMatrix, setup)
    size(a) == size(b) || throw(DimensionMismatch("$(size(a)) vs $(size(b))"))
    (; weights, bins) = setup
    length(weights) == size(a, 1) || throw(DimensionMismatch("$(length(weights)) weights for $(size(a, 1)) rows"))
    difference_sum, reference_sum, difference_max, reference_max = 0.0, 0.0, 0.0, 0.0
    binned_difference = map(((_, nbins),) -> zeros(nbins), bins)
    binned_reference = map(((_, nbins),) -> zeros(nbins), bins)
    @inbounds for k in axes(a, 2), i in axes(a, 1)
        ai, bi = widen_float(a[i, k]), widen_float(b[i, k])
        difference, reference = abs2(ai - bi), abs2(bi)
        difference_max = max(difference_max, difference)        # `max` propagates NaN
        reference_max = max(reference_max, reference)
        difference_sum += weights[i] * difference
        reference_sum += weights[i] * reference
        for (binning, (bin_of_row, _)) in pairs(bins)
            binned_difference[binning][bin_of_row[i]] += weights[i] * difference
            binned_reference[binning][bin_of_row[i]] += weights[i] * reference
        end
    end
    breakdown = Dict(
        string(binning) => Dict(
                "difference" => Float32.(sqrt.(binned_difference[binning] ./ reference_sum)),
                "reference" => Float32.(sqrt.(binned_reference[binning] ./ reference_sum)),
            ) for binning in keys(bins)
    )
    return Dict(
        "l2" => sqrt(difference_sum / reference_sum),
        "max" => sqrt(difference_max) / sqrt(reference_max),
        "breakdown" => breakdown,
    )
end

widen_float(x::Real) = Float64(x)
widen_float(x::Complex) = ComplexF64(x)

# INPUT
"""
The input coefficients (CPU, K fields) for `seed`: `randn(ComplexF32, spectrum, K)` with a fixed seed,
then one round trip (spectral → grid → spectral) with the CPU reference transform `S`, which removes
what a real field on the grid cannot hold (imaginary parts at order zero, the extra degree)."""
function transform_input(spectral_grid, S, K::Integer, seed::Integer)
    coeffs = randn(Random.Xoshiro(seed), ComplexF32, spectral_grid.spectrum, K)
    return transform(transform(coeffs, S), S)
end

checksum(x) = string(CRC32c.crc32c(reinterpret(UInt8, vec(Array(x)))); base = 16, pad = 8)

# TRANSFORM FUNCTIONS
spectral_to_grid!(field, coeffs, S) = (transform!(field, coeffs, S); return nothing)
grid_to_spectral!(coeffs, field, S) = (transform!(coeffs, field, S); return nothing)

"""
    transform_functions(architecture, S, field, coeffs) -> (; to_grid!, to_spectral!, compile_time)

The two directions of the transform `S` as the model runs them on `architecture`:
`to_grid!(field, coeffs, S)` and `to_spectral!(coeffs, field, S)`, for buffers like `field` and
`coeffs`. The generic method calls `transform!`; backend files (e.g. `backends/reactant.jl`) add
methods that compile them."""
transform_functions(::SpeedyWeather.AbstractArchitecture, S, field, coeffs) =
    (; to_grid! = spectral_to_grid!, to_spectral! = grid_to_spectral!, compile_time = 0.0)

# RECORDED TRANSFORM SETTINGS
"""Batch sizes K with a pre-planned batched Fourier transform (FFT plans), `nothing` if the
transform has no FFT plans (e.g. Reactant's truncated DFT)."""
planned_batches(S) = hasproperty(S, :rfft_plans_batched) && !isnothing(S.rfft_plans_batched) ?
    sort!(collect(keys(S.rfft_plans_batched))) : nothing

"""The bands of the transform `S` (`legendre_bands`: orders, 0-based; `dft_bands`: rings of one
hemisphere, 1-based from the pole), empty if it has none."""
function band_layout(S)
    layout = Dict{String, Any}()
    for name in (:legendre_bands, :dft_bands)
        hasproperty(S, name) || continue
        bands = getproperty(S, name)
        layout[string(name)] = isnothing(bands) ? Any[] : [
            Dict(string(key) => (value isa UnitRange ? [first(value), last(value)] : value) for (key, value) in pairs(band))
                for band in bands.bands
        ]
    end
    # orders of the Legendre bands 0-based like the degrees and orders of the breakdowns
    for band in get(layout, "legendre_bands", Any[])
        band["orders"] = band["orders"] .- 1
    end
    return layout
end

# READING
read_transform_results(path) = JSON3.read(read(path, String), Dict{String, Any}; allow_inf = true)

function write_transform_results(path, object)
    temporary = path * ".tmp"
    open(temporary, "w") do io
        JSON3.write(io, object; allow_inf = true)
        println(io)
    end
    mv(temporary, path; force = true)
    return path
end
