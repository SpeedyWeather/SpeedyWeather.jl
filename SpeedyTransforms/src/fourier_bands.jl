# =====================================================================================
# FOURIER TRANSFORM AS TRUNCATED DFT IN BANDS OF LATITUDE RINGS (dft_bands > 0)
#
# Only the orders m < mmax of a ring are needed (and of those only the ones the Legendre shortcut keeps), far
# fewer than an FFT returns on the long rings. The Fourier transform of a ring is then a truncated discrete
# Fourier transform (DFT), a small dense matrix. Two properties of the rings make the matrices small:
#
#  - East-west symmetry. The longitudes of a ring are symmetric about an axis, λ = c ± μ for the points p and
#    n + 1 - p of a ring with n points. The sum and the difference of the two points of a pair only need
#    cosines and sines, respectively, so that a ring has two matrices (orders × n/2) instead of one of
#    (2 orders × n): half the size. Needs an even number of points on every ring.
#  - Bands. A short ring near the poles has fewer points and fewer orders. The rings are grouped into
#    `dft_bands` bands of consecutive rings, each padded only to its own longest ring and highest order, one
#    batched matrix product per band and direction (batched over the rings and cosines/sines).
#
# With the points p = 1..n of a ring at 2π(p - 1)/n from its first point, the axis of symmetry at
# c = π(n - 1)/n and μ_p = π(2p - n - 1)/n, so that the points p and p' = n + 1 - p are at c ± μ_p:
#
#   grid → spectral (`rfft`):   F_m = Σ_p x_p exp(-2πi m (p - 1)/n) = exp(-imc) (A_m - i B_m)
#                               A_m = Σ_{p ≤ n/2} (x_p + x_p') cos(mμ_p),   B_m = Σ_{p ≤ n/2} (x_p - x_p') sin(mμ_p)
#   spectral → grid (`brfft`):  x_p = E_p - O_p,   x_p' = E_p + O_p   with G_m = w_m exp(imc) g_m
#                               E_p = Σ_m Re(G_m) cos(mμ_p),          O_p = Σ_m Im(G_m) sin(mμ_p)
#
# w_m = 2 is the other half of the spectrum, w_m = 1 for the mean and the Nyquist order (whose imaginary
# parts don't enter, as in `brfft`: sin(mμ_p) = 0 for m = 0, cos(mμ_p) = 0 and exp(imc) = ±i for m = n/2).
# Both directions use the same matrix of a band, W (order, pair, ring, cosines/sines) with cos(mμ_p) and
# sin(mμ_p), zero where a ring doesn't have a pair or an order (on Reactant a second copy with the first two
# dimensions swapped for the second direction, see its `fourier_bands_workspace`):
#
#   grid → spectral:  A, B[order, ring]  = Σ_pair  W[order, pair, ring, cosines/sines] (x_p ± x_p')[pair, ring]
#   spectral → grid:  E, O[pair, ring]   = Σ_order W[order, pair, ring, cosines/sines] (Re, Im G)[order, ring]
#
# SHARED BY ALL ARCHITECTURES (the first part of this file): the bands (`ring_bands`), their matrices
# (`fourier_band_matrices`), the rotations exp(-imc) (`ring_rotation`) and the `FourierBands` that hold them.
# The batch dimensions (ring, cosines/sines) are the last of a matrix: XLA wants them there, and a strided
# batched product of BLAS takes them as its one batch dimension.
#
# EXECUTED PER ARCHITECTURE:
#  - Reactant (SpeedyTransformsReactantExt): traced array operations and `dot_general`, fused by XLA with
#    the Legendre transform they exchange real arrays with. The only Fourier transform there. The solid
#    angles and the longitude offsets of the rings are folded into its rotations.
#  - KernelAbstractions (the second part of this file, GPU architectures and, for tests, the CPU): kernels
#    in place around `NNlib.batched_mul!`, which is the batched product of cuBLAS, rocBLAS or MPSGraph. They
#    replace the FFTs of the rings and compute what those compute, between the grid points and the complex
#    scratch memory of the Legendre transform: `rfft` and `brfft` of every ring from its first point. Solid
#    angles and longitude offsets stay in the Legendre transform, which doesn't know which of the two it
#    exchanges the scratch memory with.
# =====================================================================================

"""A band of consecutive latitude rings of the truncated DFT, see [`ring_bands`](@ref)."""
const RingBand = @NamedTuple{rings::UnitRange{Int}, npairs::Int, N_orders::Int}

"""$(TYPEDSIGNATURES)
Bands of consecutive latitude rings (of one hemisphere, `nlons` their numbers of longitudes) for the truncated
DFT: about `nbands` bands of equal numbers of rings, each `(; rings, npairs, N_orders)` with the number of
east-west pairs of its longest ring and the largest number of orders `norders` of its rings. Consecutive bands
of the same size are merged (one band for a full grid)."""
function ring_bands(nlons::AbstractVector{<:Integer}, norders::AbstractVector{<:Integer}, nbands::Integer)
    nlat_half = length(nlons)
    edges = unique(round.(Int, range(0, nlat_half; length = min(nbands, nlat_half) + 1)))
    bands = RingBand[]
    for b in 1:(length(edges) - 1)
        rings = (edges[b] + 1):edges[b + 1]
        npairs, N_orders = maximum(view(nlons, rings)) ÷ 2, maximum(view(norders, rings))
        if !isempty(bands) && (bands[end].npairs, bands[end].N_orders) == (npairs, N_orders)
            bands[end] = (; rings = first(bands[end].rings):last(rings), npairs, N_orders)
        else
            push!(bands, (; rings, npairs, N_orders))
        end
    end
    return bands
end

"""$(TYPEDSIGNATURES)
Bands of rings with all orders of a ring up to its Nyquist frequency, at most `mmax`."""
ring_bands(nlons::AbstractVector{<:Integer}, mmax::Integer, nbands::Integer) =
    ring_bands(nlons, min.(mmax, nlons .÷ 2 .+ 1), nbands)

"""$(TYPEDSIGNATURES)
Number of orders of every ring in the truncated DFT: those the Legendre transform keeps (`mmax_truncation`,
the 0-based highest order per ring) up to the Nyquist frequency of the ring."""
ring_orders(nlons::AbstractVector{<:Integer}, mmax_truncation::AbstractVector{<:Integer}) =
    min.(mmax_truncation .+ 1, nlons .÷ 2 .+ 1)

"""$(TYPEDSIGNATURES)
The rotation exp(-imc) of order `m` (0-based) on a ring of `nlon` points, with c = π (nlon - 1) / nlon the
axis of the east-west symmetry of the ring from its first point, in Float64. The argument is reduced exactly
in integers."""
ring_rotation(m::Integer, nlon::Integer) = conj(cispi(mod(m * (nlon - 1), 2nlon) / nlon))

"""Fourier transform as truncated DFT in bands of latitude rings, the value of the field `dft_bands` of a
[`SpectralTransform`](@ref) with `dft_bands > 0`, see the comment at the top of `src/fourier_bands.jl`.
Fields are
$(TYPEDFIELDS)"""
struct FourierBands{MatricesType, WorkspaceType}
    "Bands of consecutive latitude rings, see [`ring_bands`](@ref)"
    bands::Vector{RingBand}

    "Per band its matrix of cosines and sines W (order, pair, ring, cosines/sines), flattened (a vector of them, a tuple on Reactant)"
    matrices::MatricesType

    "What the transform needs beyond the matrices on its architecture, see [`fourier_bands_workspace`](@ref)"
    workspace::WorkspaceType
end

"""$(TYPEDSIGNATURES)
Matrices of the Fourier transform as truncated DFT in `dft_bands` bands of latitude rings with the east-west
symmetry of the rings, for any architecture: the bands of [`ring_bands`](@ref) and per band the matrix W
(order, pair, ring, cosines/sines) of cos(mμ_p) and sin(mμ_p), flattened, zero where a ring doesn't have a
pair or an order. `nlons` are the numbers of longitudes of the rings of a hemisphere and `mmax_truncation` the
highest order (0-based) the Legendre transform keeps on a ring; only those orders are transformed. The phases
are computed in Float64 with the argument reduced exactly in integers. `workspace` is what the transform needs
beyond the matrices on `architecture`, see [`fourier_bands_workspace`](@ref)."""
function fourier_band_matrices(
        architecture::AbstractArchitecture,
        ::Type{NF},
        dft_bands::Integer,
        nlons::AbstractVector{<:Integer},
        mmax_truncation::AbstractVector{<:Integer};
        workspace_kwargs...
    ) where {NF}
    all(iseven, nlons) || throw(ArgumentError("dft_bands > 0 needs an even number of longitudes on every latitude ring."))
    norders = ring_orders(nlons, mmax_truncation)
    bands = ring_bands(nlons, norders, dft_bands)
    host_matrices = map(bands) do (; rings, npairs, N_orders)
        W = zeros(NF, N_orders, npairs, length(rings), 2)
        for (jb, j) in enumerate(rings)
            n = nlons[j]
            for m in 0:(norders[j] - 1), p in 1:(n ÷ 2)
                phase = cispi(mod(m * (2p - n - 1), 2n) / n)    # exp(imμ_p), μ_p = π (2p - n - 1) / n
                W[m + 1, p, jb, 1], W[m + 1, p, jb, 2] = real(phase), imag(phase)
            end
        end
        W
    end
    matrices = [on_architecture(architecture, vec(W)) for W in host_matrices]
    workspace = fourier_bands_workspace(architecture, NF, bands, nlons, norders; host_matrices, workspace_kwargs...)
    return FourierBands(bands, band_container(architecture, matrices), workspace)
end

# =====================================================================================
# TRUNCATED DFT IN BANDS OF LATITUDE RINGS WITH KERNELS AND `NNlib.batched_mul!`
#
# Three steps per direction, the kernels each one launch for all bands:
#
#   grid → spectral:  1. `pair_points_kernel!`: sums and differences of the pairs of points into X
#                     2. Y = W ⊠ X per band
#                     3. `rotate_orders_kernel!`: exp(-imc) (A_m - i B_m) from Y into the scratch memory of the
#                        Legendre transform
#   spectral → grid:  1. `unrotate_orders_kernel!`: real and imaginary parts of G_m into Y
#                     2. X = Wᵀ ⊠ Y per band
#                     3. `unpair_points_kernel!`: the two points of every pair from X into the field
#
# The operands X (pair, column, ring × cosines/sines) and Y (order, column, ring × cosines/sines) of all
# bands are two flat scratch vectors, sized for `nlayers` layers. The columns are the northern rings of the
# layers, k for layer k, then the southern, K + k. A transform of K layers uses the first elements of a
# band's part of them, so that the products always see dense arrays of (rows, 2K, batch), whatever K.
# =====================================================================================

"""Index tables and scratch memory of the truncated DFT in bands of latitude rings with kernels, see the
comment above. The tables are `Int32` with one row per thread of a kernel. Fields are
$(TYPEDFIELDS)"""
struct FourierBandsWorkspace{VectorType, IndexMatrixType, VectorComplexType}
    "Operands X (pair, column, ring × cosines/sines) of all bands, one after the other"
    pairs::VectorType

    "Operands Y (order, column, ring × cosines/sines) of all bands, one after the other"
    orders::VectorType

    "Per (pair, ring) of all bands: ring j, pair p (padding beyond the pairs of the ring)"
    pair_rows::IndexMatrixType

    "Per (order, ring) of all bands: ring j, order m (1-based, padding beyond the orders of the ring)"
    order_rows::IndexMatrixType

    "Per row of `order_rows`: exp(-imc) with the axis of symmetry c of the ring from its first point"
    rotation::VectorComplexType

    "Per ring: points, orders, first point of the northern ring - 1, of the southern ring - 1 (-1: none, the ring on the Equator), band, ring index in the band - 1"
    ring_layout::IndexMatrixType

    "Per band: offset of its pairs, number of pairs, offset of its orders, number of orders, number of rings"
    band_layout::IndexMatrixType

    "Offset of the pairs of every band in `pairs`, on the host"
    pair_offsets::Vector{Int}

    "Offset of the orders of every band in `orders`, on the host"
    order_offsets::Vector{Int}

    "Number of layers the operands are for, the most a transform in bands can have"
    nlayers::Int
end

"""$(TYPEDSIGNATURES)
What the truncated DFT in bands of latitude rings needs on `architecture` beyond its matrices: the index
tables and scratch memory of the kernels, a [`FourierBandsWorkspace`](@ref) for up to `nlayers` layers.
`norders` are the numbers of orders of the rings (`ring_orders`), `rings` the grid points of all `nlat` rings.
On Reactant, which transforms with traced array operations, instead its rotations with the solid angles and
longitude offsets of the rings and a copy of the matrices (`host_matrices`, the matrices of the bands on the
host) in the layout of the other direction (SpeedyTransformsReactantExt)."""
function fourier_bands_workspace(
        architecture::AbstractArchitecture,
        ::Type{NF},
        bands::AbstractVector{RingBand},
        nlons::AbstractVector{<:Integer},
        norders::AbstractVector{<:Integer};
        nlayers::Integer,
        rings::AbstractVector,
        nlat::Integer,
        kwargs...                   # of the rotations and matrices on Reactant, unused
    ) where {NF}
    nlat_half = length(nlons)
    nbands = length(bands)

    # LAYOUT of the scratch vectors, for `nlayers` layers (2nlayers columns: northern and southern rings)
    pair_sizes = [band.npairs * 2nlayers * 2length(band.rings) for band in bands]
    order_sizes = [band.N_orders * 2nlayers * 2length(band.rings) for band in bands]
    max(sum(pair_sizes), sum(order_sizes)) <= typemax(Int32) || throw(
        ArgumentError(
            "The operands of the truncated DFT in bands of rings for $nlayers layers have more elements than " *
                "the Int32 index tables of its kernels can address. Use `dft_bands = 0` (FFTs) or fewer layers."
        )
    )
    pair_offsets = cumsum([0; pair_sizes[1:(end - 1)]])
    order_offsets = cumsum([0; order_sizes[1:(end - 1)]])

    # INDEX TABLES, their rows in the order of the operands (ring by ring), so that neighbouring threads of a
    # kernel read and write neighbouring elements
    band_layout = zeros(Int32, nbands, 5)
    ring_layout = zeros(Int32, nlat_half, 6)
    pair_rows = zeros(Int32, sum(band -> band.npairs * length(band.rings), bands), 2)
    order_rows = zeros(Int32, sum(band -> band.N_orders * length(band.rings), bands), 2)
    rotation = zeros(Complex{NF}, size(order_rows, 1))
    pair_row = order_row = 0
    for (b, band) in enumerate(bands)
        band_layout[b, :] .= (pair_offsets[b], band.npairs, order_offsets[b], band.N_orders, length(band.rings))
        for (jb, j) in enumerate(band.rings)
            j_south = nlat - j + 1          # the ring on the Equator (odd number of rings) is its own southern ring
            first_south = j_south == j ? -1 : first(rings[j_south]) - 1
            ring_layout[j, :] .= (nlons[j], norders[j], first(rings[j]) - 1, first_south, b, jb - 1)

            for p in 1:band.npairs
                pair_row += 1
                pair_rows[pair_row, :] .= (j, p)
            end
            for m in 1:band.N_orders        # 1-based
                order_row += 1
                order_rows[order_row, :] .= (j, m)
                m <= norders[j] && (rotation[order_row] = ring_rotation(m - 1, nlons[j]))
            end
        end
    end

    return FourierBandsWorkspace(
        on_architecture(architecture, zeros(NF, sum(pair_sizes))),
        on_architecture(architecture, zeros(NF, sum(order_sizes))),
        on_architecture(architecture, pair_rows),
        on_architecture(architecture, order_rows),
        on_architecture(architecture, rotation),
        on_architecture(architecture, ring_layout),
        on_architecture(architecture, band_layout),
        pair_offsets, order_offsets, Int(nlayers),
    )
end

"""$(TYPEDSIGNATURES)
Is the Fourier transform of `K` layers with `S` a truncated DFT in bands of latitude rings with kernels (in
place of FFTs)? With `dft_bands > 0` on every architecture but Reactant (which has its own transform), if
its scratch memory holds `K` layers."""
@inline fourier_in_bands(S::SpectralTransform, K::Integer) =
    S.dft_bands isa FourierBands{<:Any, <:FourierBandsWorkspace} && K <= S.dft_bands.workspace.nlayers

"""$(TYPEDSIGNATURES)
The matrix W (order, pair, ring × cosines/sines) of band `b` and its operands X (pair, 2K, ring ×
cosines/sines) and Y (order, 2K, ring × cosines/sines) for a transform of `K` layers, dense arrays without
a copy."""
function ring_band_arrays(fourier_bands::FourierBands, b::Integer, K::Integer)
    (; rings, npairs, N_orders) = fourier_bands.bands[b]
    (; pairs, orders, pair_offsets, order_offsets) = fourier_bands.workspace
    nbatch = 2 * length(rings)
    W = reshape(fourier_bands.matrices[b], N_orders, npairs, nbatch)
    X = reshape(view(pairs, (pair_offsets[b] + 1):(pair_offsets[b] + npairs * 2K * nbatch)), npairs, 2K, nbatch)
    Y = reshape(view(orders, (order_offsets[b] + 1):(order_offsets[b] + N_orders * 2K * nbatch)), N_orders, 2K, nbatch)
    return W, X, Y
end

# linear index of (row, column, batch + 1) in the pairs or orders of a band that start at `offset` with `nrows`
# rows, for a transform of K layers (2K columns); the sines are `nrows * 2K * nrings` further than the cosines
@inline ring_band_index(offset, nrows, row, column, batch, K) = offset + row + nrows * (column - 1 + 2 * K * batch)

# GRID TO SPECTRAL, step 1: one thread per (pair, ring) of all bands and layer
@kernel inbounds = true function pair_points_kernel!(
        pairs,                      # output, operands X of all bands
        field_data,                 # input, grid points
        pair_rows,                  # (ring, pair) per row
        ring_layout,                # (points, orders, first point north - 1, south - 1 or -1, band, ring index - 1) per ring
        band_layout,                # (pair offset, pairs, order offset, orders, rings) per band
        K,                          # number of layers of this transform
    )
    row, k = @index(Global, NTuple)
    j = pair_rows[row, 1]
    p = pair_rows[row, 2]
    nlon = ring_layout[j, 1]
    b = ring_layout[j, 5]
    npairs = band_layout[b, 2]
    north_index = ring_band_index(band_layout[b, 1], npairs, p, k, ring_layout[j, 6], K)
    south_index = north_index + npairs * K              # column K + k
    sines = npairs * 2 * K * band_layout[b, 5]          # cosines/sines is the outer batch dimension

    # zeros beyond the pairs of the ring (the products read them), and for the southern copy of the ring on
    # the Equator, which is transformed once, as northern ring
    north_sum = zero(eltype(pairs))
    north_difference = zero(eltype(pairs))
    south_sum = zero(eltype(pairs))
    south_difference = zero(eltype(pairs))
    if 2 * p <= nlon
        first_north = ring_layout[j, 3]
        west = field_data[first_north + p, k]
        east = field_data[first_north + nlon + 1 - p, k]
        north_sum = west + east
        north_difference = west - east
        first_south = ring_layout[j, 4]
        if first_south >= 0
            west = field_data[first_south + p, k]
            east = field_data[first_south + nlon + 1 - p, k]
            south_sum = west + east
            south_difference = west - east
        end
    end
    pairs[north_index] = north_sum
    pairs[north_index + sines] = north_difference
    pairs[south_index] = south_sum
    pairs[south_index + sines] = south_difference
end

# GRID TO SPECTRAL, step 3: one thread per (order, ring) of all bands and layer, the padding idle
@kernel inbounds = true function rotate_orders_kernel!(
        f_north,                    # output, scratch memory for the Legendre transform, northern rings
        f_south,                    # and southern rings
        orders,                     # input, results Y of all bands
        order_rows,                 # (ring, order) per row
        rotation,                   # exp(-imc) per row
        ring_layout,                # (points, orders, first point north - 1, south - 1 or -1, band, ring index - 1) per ring
        band_layout,                # (pair offset, pairs, order offset, orders, rings) per band
        K,                          # number of layers of this transform
    )
    row, k = @index(Global, NTuple)
    j = order_rows[row, 1]
    m = order_rows[row, 2]
    if m <= ring_layout[j, 2]
        b = ring_layout[j, 5]
        N_orders = band_layout[b, 4]
        north_index = ring_band_index(band_layout[b, 3], N_orders, m, k, ring_layout[j, 6], K)
        south_index = north_index + N_orders * K
        sines = N_orders * 2 * K * band_layout[b, 5]

        # F = exp(-imc) (A - iB) with the sums A of the cosines and B of the sines
        o = rotation[row]
        f_north[m, k, j] = o * Complex(orders[north_index], -orders[north_index + sines])
        f_south[m, k, j] = o * Complex(orders[south_index], -orders[south_index + sines])
    end
end

# SPECTRAL TO GRID, step 1: one thread per (order, ring) of all bands and layer
@kernel inbounds = true function unrotate_orders_kernel!(
        orders,                     # output, operands Y of all bands
        g_north,                    # input, Legendre-transformed northern rings
        g_south,                    # and southern rings
        order_rows,                 # (ring, order) per row
        rotation,                   # exp(-imc) per row
        ring_layout,                # (points, orders, first point north - 1, south - 1 or -1, band, ring index - 1) per ring
        band_layout,                # (pair offset, pairs, order offset, orders, rings) per band
        K,                          # number of layers of this transform
    )
    row, k = @index(Global, NTuple)
    j = order_rows[row, 1]
    m = order_rows[row, 2]
    b = ring_layout[j, 5]
    N_orders = band_layout[b, 4]
    north_index = ring_band_index(band_layout[b, 3], N_orders, m, k, ring_layout[j, 6], K)
    south_index = north_index + N_orders * K
    sines = N_orders * 2 * K * band_layout[b, 5]

    north = zero(eltype(g_north))   # zeros where the ring doesn't have the order: the product reads them
    south = zero(eltype(g_south))
    if m <= ring_layout[j, 2]
        # G = w exp(imc) g with the weight w of the other half of the spectrum, which the mean and the
        # Nyquist order don't have
        nlon = ring_layout[j, 1]
        weight = ifelse((m == 1) | (2 * (m - 1) == nlon), 1, 2)
        o = weight * conj(rotation[row])
        north = o * g_north[m, k, j]
        south = o * g_south[m, k, j]
    end
    orders[north_index] = real(north)
    orders[north_index + sines] = imag(north)
    orders[south_index] = real(south)
    orders[south_index + sines] = imag(south)
end

# SPECTRAL TO GRID, step 3: one thread per (pair, ring) of all bands and layer, the padding idle, so that
# every grid point is written by one thread
@kernel inbounds = true function unpair_points_kernel!(
        field_data,                 # output, grid points
        pairs,                      # input, results X of all bands
        pair_rows,                  # (ring, pair) per row
        ring_layout,                # (points, orders, first point north - 1, south - 1 or -1, band, ring index - 1) per ring
        band_layout,                # (pair offset, pairs, order offset, orders, rings) per band
        K,                          # number of layers of this transform
        add,                        # accumulate onto `field_data` instead of overwriting it?
    )
    row, k = @index(Global, NTuple)
    j = pair_rows[row, 1]
    p = pair_rows[row, 2]
    nlon = ring_layout[j, 1]
    if 2 * p <= nlon
        b = ring_layout[j, 5]
        npairs = band_layout[b, 2]
        north_index = ring_band_index(band_layout[b, 1], npairs, p, k, ring_layout[j, 6], K)
        south_index = north_index + npairs * K
        sines = npairs * 2 * K * band_layout[b, 5]

        # the two points of a pair: the even part (cosines) minus and plus the odd part (sines)
        first_north = ring_layout[j, 3]
        west = pairs[north_index] - pairs[north_index + sines]
        east = pairs[north_index] + pairs[north_index + sines]
        field_data[first_north + p, k] = add ? field_data[first_north + p, k] + west : west
        field_data[first_north + nlon + 1 - p, k] = add ? field_data[first_north + nlon + 1 - p, k] + east : east

        first_south = ring_layout[j, 4]
        if first_south >= 0         # not for the ring on the Equator, it is its own southern ring
            west = pairs[south_index] - pairs[south_index + sines]
            east = pairs[south_index] + pairs[south_index + sines]
            field_data[first_south + p, k] = add ? field_data[first_south + p, k] + west : west
            field_data[first_south + nlon + 1 - p, k] = add ? field_data[first_south + nlon + 1 - p, k] + east : east
        end
    end
end

"""$(TYPEDSIGNATURES)
(Forward) Fourier transform (grid to spectral) as truncated DFT in bands of latitude rings with kernels and
`NNlib.batched_mul!`, see the comment above. Called from `_fourier!` in place of the FFTs with
`S.dft_bands > 0`, with the same arguments and the same result on the orders the Legendre transform reads."""
function _fourier_bands!(                   # GRID TO SPECTRAL
        f_north::AbstractArray{<:Complex, 3},   # Fourier-transformed output
        f_south::AbstractArray{<:Complex, 3},   # and for southern latitudes
        field::AbstractField,                   # gridded input
        S::SpectralTransform,                   # precomputed transform
    )
    (; architecture) = S
    fourier_bands = S.dft_bands
    (; pairs, orders, pair_rows, order_rows, rotation, ring_layout, band_layout) = fourier_bands.workspace
    K = size(field, 2)                  # layers of this transform, may be fewer than S.nlayers

    @assert eltype(field) == eltype(S) "Number format of grid $(eltype(field)) and SpectralTransform $(eltype(S)) need to match."
    @boundscheck ismatching(S, field) || throw(DimensionMismatch(S, field))
    @boundscheck K <= fourier_bands.workspace.nlayers || throw(DimensionMismatch(S, field))
    @boundscheck (
        size(f_north) == size(f_south) && size(f_north, 1) == S.nfreq_max &&
            size(f_north, 3) == S.grid.nlat_half && size(f_north, 2) >= K
    ) || throw(DimensionMismatch(S, field))

    launch!(
        architecture, ArrayWorkOrder, (size(pair_rows, 1), K), pair_points_kernel!,
        pairs, field.data, pair_rows, ring_layout, band_layout, K
    )

    for b in eachindex(fourier_bands.bands)
        W, X, Y = ring_band_arrays(fourier_bands, b, K)
        NNlib.batched_mul!(Y, W, X)
    end

    launch!(
        architecture, ArrayWorkOrder, (size(order_rows, 1), K), rotate_orders_kernel!,
        f_north, f_south, orders, order_rows, rotation, ring_layout, band_layout, K
    )
    return nothing
end

"""$(TYPEDSIGNATURES)
Inverse Fourier transform (spectral to grid) as truncated DFT in bands of latitude rings with kernels and
`NNlib.batched_mul!`, see the comment above. Called from `_fourier!` in place of the FFTs with
`S.dft_bands > 0`, with the same arguments and the same result."""
function _fourier_bands!(                   # SPECTRAL TO GRID
        field::AbstractField,                   # gridded output
        g_north::AbstractArray{<:Complex, 3},   # Legendre-transformed input
        g_south::AbstractArray{<:Complex, 3},   # and for southern latitudes
        S::SpectralTransform;                   # precomputed transform
        add::Bool = false,                      # accumulate onto `field`? (used by Enzyme adjoint rule)
    )
    (; architecture) = S
    fourier_bands = S.dft_bands
    (; pairs, orders, pair_rows, order_rows, rotation, ring_layout, band_layout) = fourier_bands.workspace
    K = size(field, 2)                  # layers of this transform, may be fewer than S.nlayers

    @boundscheck ismatching(S, field) || throw(DimensionMismatch(S, field))
    @boundscheck K <= fourier_bands.workspace.nlayers || throw(DimensionMismatch(S, field))
    @boundscheck (
        size(g_north) == size(g_south) && size(g_north, 1) == S.nfreq_max &&
            size(g_north, 3) == S.grid.nlat_half && size(g_north, 2) >= K
    ) || throw(DimensionMismatch(S, field))

    launch!(
        architecture, ArrayWorkOrder, (size(order_rows, 1), K), unrotate_orders_kernel!,
        orders, g_north, g_south, order_rows, rotation, ring_layout, band_layout, K
    )

    for b in eachindex(fourier_bands.bands)
        W, X, Y = ring_band_arrays(fourier_bands, b, K)
        NNlib.batched_mul!(X, NNlib.batched_transpose(W), Y)
    end

    launch!(
        architecture, ArrayWorkOrder, (size(pair_rows, 1), K), unpair_points_kernel!,
        field.data, pairs, pair_rows, ring_layout, band_layout, K, add
    )
    return nothing
end
