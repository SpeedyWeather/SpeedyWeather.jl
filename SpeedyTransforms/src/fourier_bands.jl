# =====================================================================================
# FOURIER TRANSFORM AS TRUNCATED DFT IN BANDS OF LATITUDE RINGS (dft_bands > 0)
#
# Notation as in the documentation (docs/src/speedytransforms.md, "Truncated discrete Fourier transform") and
# Gelbrecht et al. 2027: ring j at latitude φ_j has N_j points at the longitudes λ_i = λ_1 + 2π(i - 1)/N_j,
# i = 1..N_j, with the values f(λ_i) (φ_j dropped). Only the orders m = 0..M_j of a ring are needed, those the
# Legendre transform keeps (Legendre shortcut, `mmax_truncation`) up to the Nyquist frequency N_j/2 of the
# ring, far fewer than an FFT returns on the long rings. The Fourier transform of a ring is then a truncated
# discrete Fourier transform (DFT), a small dense matrix,
#
#   grid → spectral (`rfft`):   f̂_m(φ_j) = Σ_i f(λ_i) exp(-imλ_i)
#   spectral → grid (`brfft`):  f(λ_i) = Σ_m c_m Re(g_m(φ_j) exp(imλ_i)),   c_m = 1 for m = 0 and m = N_j/2, 2 otherwise
#
# from the coefficients g_m(φ_j) of the inverse Legendre transform. Three properties of the rings make the
# matrices small:
#
#  - East-west symmetry. The longitudes of a ring are symmetric about an axis λ̄_j: with λ' = λ - λ̄_j the
#    points p and N_j + 1 - p of a ring are at λ̄_j ± λ'_p. The sum and the difference of the two points of a
#    pair only need cosines and sines, respectively, so that a ring has two matrices (orders × N_j/2) instead
#    of one of (2 orders × N_j): half the size. Needs an even number of points on every ring.
#  - Four-point symmetry. A ring is also symmetric about the axis a quarter of the ring further: half a ring
#    from the pair at λ̄_j ± λ' is the pair at λ̄_j ± (λ' + π), whose cosines and sines are those at λ' times
#    (-1)^m. The four points of such a quad combine into two sums and two differences, one of each for the
#    even (E) and for the odd (O) orders, so that a ring has four matrices (orders/2 × N_j/4): half the size
#    again and half the arithmetic. Needs a multiple of four points on every ring (all grids of RingGrids
#    have that).
#  - Bands. A short ring near the poles has fewer points and fewer orders. The rings are grouped into B
#    (`dft_bands`) bands of consecutive rings, each padded only to its own longest ring and highest order, one
#    batched matrix product per band and direction (batched over the rings and the parts of the symmetry).
#    If all rings of a band have the same number of points and of orders (all rings of a full grid) they
#    have the same matrix. It is then stored once, with the rings as the columns of the operand of the one
#    product of the band instead of as its batch with a copy of the matrix per ring (`shares_ring_matrices`,
#    on all architectures but Reactant).
#
# With the axis of symmetry λ̄_j = λ_1 + π(N_j - 1)/N_j and λ'_p = π(2p - N_j - 1)/N_j, so that the points p
# and N_j + 1 - p are at λ̄_j ± λ'_p, and the coefficients rotated to the axis, g̃_m = g_m(φ_j) exp(imλ̄_j):
#
#   grid → spectral:  f̂_m(φ_j) = exp(-imλ̄_j) (A_m - i B_m)
#                     A_m = Σ_{p ≤ N_j/2} (f(λ_p) + f(λ_{N_j+1-p})) cos(mλ'_p)
#                     B_m = Σ_{p ≤ N_j/2} (f(λ_p) - f(λ_{N_j+1-p})) sin(mλ'_p)
#   spectral → grid:  f(λ_p) = C_p + S_p,   f(λ_{N_j+1-p}) = C_p - S_p
#                     C_p = Σ_m c_m cos(mλ'_p) Re g̃_m,   S_p = -Σ_m c_m sin(mλ'_p) Im g̃_m
#
# The imaginary parts of the mean and of the Nyquist order don't enter, as in `brfft`: sin(mλ'_p) = 0 for
# m = 0, cos(mλ'_p) = 0 and exp(imλ̄_j) = ±i for m = N_j/2.
#
# With the four-point symmetry the sums over the pairs p ≤ N_j/2 become sums over the quads q ≤ N_j/4, of the
# points f₁ = f(λ_q) and f₂ = f(λ_{N_j+1-q}) at λ̄_j ± λ'_q and f₃ = f(λ_{N_j/2+q}) and f₄ = f(λ_{N_j/2+1-q})
# at λ̄_j ± (λ'_q + π), with C = C^E + C^O and S = S^E + S^O split into the sums over the even and the odd
# orders:
#
#   grid → spectral:  A_m = Σ_q ((f₁ + f₂) + (-1)^m (f₃ + f₄)) cos(mλ'_q)
#                     B_m = Σ_q ((f₁ - f₂) + (-1)^m (f₃ - f₄)) sin(mλ'_q)
#   spectral → grid:  f₁, f₂ = (C^E + C^O) ± (S^E + S^O),    f₃, f₄ = (C^E - C^O) ± (S^E - S^O)
#
# As matrix products with (D_j^{+,P})_qm = cos(mλ'_q) and (D_j^{-,P})_qm = sin(mλ'_q) of the even (P = E) and
# the odd orders (P = O) of ring j, the sums and differences u± = f₁ ± f₂ and v± = f₃ ± f₄ of the points of
# its quads, f̃_m = f̂_m(φ_j) exp(imλ̄_j) = A_m - i B_m and the diagonal matrices 𝐂^E, 𝐂^O (bold C, not the
# sums C^E, C^O) of the factors c_m:
#
#   grid → spectral:  Re f̃^E = (D^{+,E})ᵀ (u⁺ + v⁺),    Im f̃^E = -(D^{-,E})ᵀ (u⁻ + v⁻)
#                     Re f̃^O = (D^{+,O})ᵀ (u⁺ - v⁺),    Im f̃^O = -(D^{-,O})ᵀ (u⁻ - v⁻)
#   spectral → grid:  c^E = D^{+,E} 𝐂^E Re g̃^E,          s^E = -D^{-,E} 𝐂^E Im g̃^E      (and so for O)
#                     f₁, f₂ = (c^E + c^O) ± (s^E + s^O),  f₃, f₄ = (c^E - c^O) ± (s^E - s^O)
#
# Both directions use the same matrix of a band, W (row, quad, ring, part): the matrices D of its rings
# transposed, zero where a ring doesn't have a quad or an order. Its rows are the orders of a parity (order m
# in row m ÷ 2 + 1), its four parts (D^{+,E})ᵀ, (D^{+,O})ᵀ, (D^{-,E})ᵀ and (D^{-,O})ᵀ, the cosines of the even
# orders, the cosines of the odd orders, the sines of the even orders and the sines of the odd orders, and
# the operands are in the same four parts:
#
#   grid → spectral:  Y[row, ring, part] = Σ_quad W[row, quad, ring, part] X[quad, ring, part]
#                     from X = u⁺ + v⁺, u⁺ - v⁺, u⁻ + v⁻, u⁻ - v⁻ to Y = Re f̃^E, Re f̃^O, -Im f̃^E, -Im f̃^O
#   spectral → grid:  X[quad, ring, part] = Σ_row W[row, quad, ring, part] Y[row, ring, part]
#                     from Y = 𝐂^E Re g̃^E, 𝐂^O Re g̃^O, -𝐂^E Im g̃^E, -𝐂^O Im g̃^O to X = c^E, c^O, s^E, s^O
#
# ZONAL-MEAN SHIFT (`dft_shift` of the `SpectralTransform`, on by default). The products accumulate the order m = 0 of a ring,
# its sum, in the number format of the transform, from many terms of one sign: with a rounding error that is
# several times (on Reactant 10 to 30 times) that of an FFT, which adds in pairs. A constant taken off all
# points of a ring only changes that order, by the constant times the number of points. With the shift the
# transform from grid to spectral therefore takes a constant near its points off every ring, so that the
# products only add small residuals, and adds it back to m = 0:
#
#   shift s of a ring:  the sum of the four points of its first quad
#   before the product: s/4 off the four points of every quad of the ring; only u⁺ + v⁺, the sum for the
#                       cosines of the even orders, changes with it
#   after the product:  s times the sum of the row of m = 0 in the matrix, the number of quads of the ring
#                       (`dft_shift_weight`), onto A_0
#
# The transform from spectral to grid and the matrices are the same with and without it.
#
# SHARED BY ALL ARCHITECTURES (the first part of this file): the bands (`ring_bands`), their matrices
# (`fourier_band_matrices`), the rotations exp(-imλ̄_j) (`ring_rotation`) and the `FourierBands` that hold them.
# The batch dimensions (ring, part) are the last of a matrix: XLA wants them there, and a strided batched
# product of BLAS takes them as its one batch dimension.
#
# EXECUTED PER ARCHITECTURE:
#  - Reactant (SpeedyTransformsReactantExt): traced array operations and `dot_general`, fused by XLA with
#    the Legendre transform they exchange real arrays with. The only Fourier transform there. The solid
#    angles ΔΩ_j and the longitude offsets λ_1 of the rings are folded into its rotations.
#  - KernelAbstractions (the second part of this file, GPU architectures and, for tests, the CPU): kernels
#    in place around `NNlib.batched_mul!`, which is the batched product of cuBLAS, rocBLAS or MPSGraph.
#    They replace the FFTs of the rings and compute what those compute, between the grid points and the
#    complex scratch memory of the Legendre transform: `rfft` and `brfft` of every ring from its first
#    point (λ_1 = 0). Solid angles and longitude offsets stay in the Legendre transform, which doesn't know
#    which of the two it exchanges the scratch memory with.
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
The rotation exp(-imλ̄) of order `m` (0-based) on a ring of `nlon` = N points, with λ̄ = π (N - 1) / N the
axis of the east-west symmetry of the ring from its first point (λ_1 = 0), in Float64. The argument is
reduced exactly in integers."""
ring_rotation(m::Integer, nlon::Integer) = conj(cispi(mod(m * (nlon - 1), 2nlon) / nlon))

"""$(TYPEDSIGNATURES)
Do the rings of a band of the truncated DFT share one matrix on `architecture` when their matrices are the
same?

The DFT matrix of a ring only depends on its number of points and of orders. If all rings of a band have the
same of both, as all rings of a full grid do, they all have the same matrix W. The product of a band is
batched over its rings, W₁ * x₁, W₂ * x₂, ..., with a matrix per ring. Where the rings share the matrix, W is
stored once instead and the rings are the columns of its operand, W * [x₁ x₂ ...]: still one product per
band, with the same result. It takes the memory of one matrix instead of one per ring (1.6 MB instead of
1.2 GB for a full Gaussian grid at T512) and is faster (the products 1.3 to 2.9 times from T64 to T512 on an
Nvidia A40).

`true` on every architecture but Reactant, whose product of a band is always batched over the rings, with a
copy of the matrix per ring."""
shares_ring_matrices(architecture::AbstractArchitecture) = shares_ring_matrices(device(architecture))
shares_ring_matrices(backend) = true
shares_ring_matrices(::ReactantDevice) = false

"""$(TYPEDSIGNATURES)
What the zonal-mean shift of a ring with `nlon` points (`dft_shift` of the `SpectralTransform`: the sum of the
four points of its first quad, a quarter of which
is taken off all points of the ring) is multiplied with when it is added back to the order m = 0: the sum of
the row of m = 0 in the matrix of the ring, which is its number of quads. The same on all architectures."""
dft_shift_weight(nlon::Integer) = nlon ÷ 4

"""$(TYPEDSIGNATURES)
Size of the matrix W (row, quad, ring × part) of a band of the truncated DFT: the rows are the orders of a
parity, the quads those of the points of its longest ring, and every ring has the four parts of the
symmetry."""
band_matrix_size(band::RingBand) = (cld(band.N_orders, 2), band.npairs ÷ 2, 4 * length(band.rings))

"""Fourier transform as truncated DFT in bands of latitude rings, the value of the field `dft_bands` of a
[`SpectralTransform`](@ref) with `dft_bands > 0`, see the comment at the top of `src/fourier_bands.jl`.
Fields are
$(TYPEDFIELDS)"""
struct FourierBands{MatricesType, WorkspaceType}
    "Bands of consecutive latitude rings, see [`ring_bands`](@ref)"
    bands::Vector{RingBand}

    "Per band its matrix of cosines and sines W (order of a parity, quad, ring, part), the transposed D_j^{±,E/O} of its rings, flattened (a vector of them, a tuple on Reactant); of one ring only if all rings of the band have the same matrix and share it, see [`shares_ring_matrices`](@ref)"
    matrices::MatricesType

    "What the transform needs beyond the matrices on its architecture, see [`fourier_bands_workspace`](@ref)"
    workspace::WorkspaceType
end

"""$(TYPEDSIGNATURES)
Matrices of the Fourier transform as truncated DFT in `dft_bands` bands of latitude rings with the four-point
symmetry of the rings, for any architecture: the bands of [`ring_bands`](@ref) and per band the matrix W
(row, quad, ring, part) of cos(mλ'_q) and sin(mλ'_q), flattened, zero where a ring doesn't have a quad of
points or an order. The rows are the orders of a parity and the parts the cosines of the even and of the odd
orders, then the sines of the even and of the odd orders: the matrices (D_j^{+,E})ᵀ, (D_j^{+,O})ᵀ,
(D_j^{-,E})ᵀ and (D_j^{-,O})ᵀ of every ring j. `nlons` are the numbers of longitudes of the
rings of a hemisphere and `mmax_truncation` the highest order (0-based) the Legendre transform keeps on a
ring; only those orders are transformed. The phases are computed in Float64 with the argument reduced exactly
in integers. A band whose rings all have the same number of points and of orders holds the matrix of one ring
only where the architecture shares it ([`shares_ring_matrices`](@ref)). `workspace` is what the transform
needs beyond the matrices on `architecture`, see [`fourier_bands_workspace`](@ref)."""
function fourier_band_matrices(
        architecture::AbstractArchitecture,
        ::Type{NF},
        dft_bands::Integer,
        nlons::AbstractVector{<:Integer},
        mmax_truncation::AbstractVector{<:Integer};
        workspace_kwargs...
    ) where {NF}
    all(nlon -> nlon % 4 == 0, nlons) ||
        throw(ArgumentError("dft_bands > 0 needs a multiple of four longitudes on every latitude ring."))
    norders = ring_orders(nlons, mmax_truncation)
    bands = ring_bands(nlons, norders, dft_bands)
    # one matrix for all rings of a band that have the same points and orders, otherwise one per ring
    rings_alike(band) = all(j -> (nlons[j], norders[j]) == (nlons[first(band.rings)], norders[first(band.rings)]), band.rings)
    nmatrices = [shares_ring_matrices(architecture) && rings_alike(band) ? 1 : length(band.rings) for band in bands]
    host_matrices = map(bands, nmatrices) do band, nmatrix
        nrows, nquads, _ = band_matrix_size(band)
        W = zeros(NF, nrows, nquads, nmatrix, 4)
        for (jb, j) in enumerate(band.rings[1:nmatrix])
            n = nlons[j]
            for m in 0:(norders[j] - 1), q in 1:(n ÷ 4)
                phase = cispi(mod(m * (2q - n - 1), 2n) / n)    # exp(imλ'_q), λ'_q = π (2q - N_j - 1) / N_j
                row, parity = m ÷ 2 + 1, m % 2                  # even and odd orders apart
                W[row, q, jb, 1 + parity], W[row, q, jb, 3 + parity] = real(phase), imag(phase)
            end
        end
        W
    end
    matrices = [on_architecture(architecture, vec(W)) for W in host_matrices]
    workspace = fourier_bands_workspace(architecture, NF, bands, nlons, norders; workspace_kwargs...)
    return FourierBands(bands, band_container(architecture, matrices), workspace)
end

# =====================================================================================
# TRUNCATED DFT IN BANDS OF LATITUDE RINGS WITH KERNELS AND `NNlib.batched_mul!`
#
# With the four-point symmetry. Three steps per direction, the kernels each one launch for all bands:
#
#   grid → spectral:  1. `fold_points_kernel!`: the sums and differences u⁺ ± v⁺ and u⁻ ± v⁻ of the four points
#                        of every quad into X, with the zonal-mean shift of their ring off the points first
#                     2. Y = W ⊠ X per band
#                     3. `rotate_orders_kernel!`: f̂_m = exp(-imλ̄_j) (A_m - i B_m) from Y into the scratch memory
#                        of the Legendre transform, with the zonal-mean shift back onto A_0
#   spectral → grid:  1. `unrotate_orders_kernel!`: c_m Re g̃_m and -c_m Im g̃_m into Y
#                     2. X = Wᵀ ⊠ Y per band
#                     3. `unfold_points_kernel!`: the four points f₁, ..., f₄ of every quad from c^E, c^O, s^E
#                        and s^O in X into the field
#
# The operands X (quad, column, ring × part) and Y (order of a parity, column, ring × part) of all bands are
# two flat scratch vectors, sized for `nlayers` layers. The columns are the northern rings of the layers, k
# for layer k, then the southern, K + k. The parts are the cosines of the even orders, of the odd orders, the
# sines of the even orders and of the odd orders, each with all rings of the band. A transform of K layers
# uses the first elements of a band's part of the vectors, so that the products always see dense arrays of
# (rows, 2K, batch), whatever K. Where the rings of a band share one matrix the same memory is read as the
# operands (rows, 2K × rings, part): the columns of the first ring, then those of the second, and so on.
# =====================================================================================

"""Index tables and scratch memory of the truncated DFT in bands of latitude rings with kernels, see the
comment above. The tables are `Int32` with one row per thread of a kernel. Fields are
$(TYPEDFIELDS)"""
struct FourierBandsWorkspace{VectorType, IndexMatrixType, VectorComplexType}
    "Operands X (quad, column, ring × part) of all bands, one after the other"
    quads::VectorType

    "Operands Y (order of a parity, column, ring × part) of all bands, one after the other"
    orders::VectorType

    "Per (quad, ring) of all bands: ring j, quad q (padding beyond the quads of the ring)"
    quad_rows::IndexMatrixType

    "Per (order, ring) of all bands: ring j, order m (1-based, padding beyond the orders of the ring)"
    order_rows::IndexMatrixType

    "Per row of `order_rows`: exp(-imλ̄_j) with the axis of symmetry λ̄_j of the ring from its first point"
    rotation::VectorComplexType

    "Per ring: points, orders, first point of the northern ring - 1, of the southern ring - 1 (-1: none, the ring on the Equator), band, ring index in the band - 1"
    ring_layout::IndexMatrixType

    "Per band: offset of its quads, number of quads, offset of its orders, number of orders of a parity, number of rings"
    band_layout::IndexMatrixType

    "Offset of the quads of every band in `quads`, on the host"
    quad_offsets::Vector{Int}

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
longitude offsets of the rings (SpeedyTransformsReactantExt)."""
function fourier_bands_workspace(
        architecture::AbstractArchitecture,
        ::Type{NF},
        bands::AbstractVector{RingBand},
        nlons::AbstractVector{<:Integer},
        norders::AbstractVector{<:Integer};
        nlayers::Integer,
        rings::AbstractVector,
        nlat::Integer,
        kwargs...                   # of the rotations on Reactant, unused
    ) where {NF}
    nlat_half = length(nlons)
    nbands = length(bands)
    matrix_sizes = [band_matrix_size(band) for band in bands]       # (orders of a parity, quads, rings × parts)

    # LAYOUT of the scratch vectors, for `nlayers` layers (2nlayers columns: northern and southern rings)
    quad_sizes = [nquads * 2nlayers * nbatch for (_, nquads, nbatch) in matrix_sizes]
    order_sizes = [nrows * 2nlayers * nbatch for (nrows, _, nbatch) in matrix_sizes]
    max(sum(quad_sizes), sum(order_sizes)) <= typemax(Int32) || throw(
        ArgumentError(
            "The operands of the truncated DFT in bands of rings for $nlayers layers have more elements than " *
                "the Int32 index tables of its kernels can address. Use `dft_bands = 0` (FFTs) or fewer layers."
        )
    )
    quad_offsets = cumsum([0; quad_sizes[1:(end - 1)]])
    order_offsets = cumsum([0; order_sizes[1:(end - 1)]])

    # INDEX TABLES, their rows in the order of the operands (ring by ring), so that neighbouring threads of a
    # kernel read and write neighbouring elements. Both parities of every row of Y have a thread: with an odd
    # number of orders in a band the last odd order is padding on all its rings
    band_layout = zeros(Int32, nbands, 5)
    ring_layout = zeros(Int32, nlat_half, 6)
    quad_rows = zeros(Int32, sum(nquads * length(band.rings) for ((_, nquads, _), band) in zip(matrix_sizes, bands)), 2)
    order_rows = zeros(Int32, sum(2nrows * length(band.rings) for ((nrows, _, _), band) in zip(matrix_sizes, bands)), 2)
    rotation = zeros(Complex{NF}, size(order_rows, 1))
    quad_row = order_row = 0
    for (b, band) in enumerate(bands)
        nrows, nquads, _ = matrix_sizes[b]
        band_layout[b, :] .= (quad_offsets[b], nquads, order_offsets[b], nrows, length(band.rings))
        for (jb, j) in enumerate(band.rings)
            j_south = nlat - j + 1          # the ring on the Equator (odd number of rings) is its own southern ring
            first_south = j_south == j ? -1 : first(rings[j_south]) - 1
            ring_layout[j, :] .= (nlons[j], norders[j], first(rings[j]) - 1, first_south, b, jb - 1)

            for q in 1:nquads
                quad_row += 1
                quad_rows[quad_row, :] .= (j, q)
            end
            for m in 1:2nrows               # 1-based
                order_row += 1
                order_rows[order_row, :] .= (j, m)
                m <= norders[j] && (rotation[order_row] = ring_rotation(m - 1, nlons[j]))
            end
        end
    end

    return FourierBandsWorkspace(
        on_architecture(architecture, zeros(NF, sum(quad_sizes))),
        on_architecture(architecture, zeros(NF, sum(order_sizes))),
        on_architecture(architecture, quad_rows),
        on_architecture(architecture, order_rows),
        on_architecture(architecture, rotation),
        on_architecture(architecture, ring_layout),
        on_architecture(architecture, band_layout),
        quad_offsets, order_offsets, Int(nlayers),
    )
end

"""$(TYPEDSIGNATURES)
Is the Fourier transform of `K` layers with `S` a truncated DFT in bands of latitude rings with kernels (in
place of FFTs)? With `dft_bands > 0` on every architecture but Reactant (which has its own transform), if
its scratch memory holds `K` layers."""
@inline fourier_in_bands(S::SpectralTransform, K::Integer) =
    S.dft_bands isa FourierBands{<:Any, <:FourierBandsWorkspace} && K <= S.dft_bands.workspace.nlayers

"""$(TYPEDSIGNATURES)
The matrix W (order of a parity, quad, ring × part) of band `b` and its operands X (quad, 2K, ring × part)
and Y (order of a parity, 2K, ring × part) for a transform of `K` layers, dense arrays without a copy. If the
rings of the band share one matrix, W (order of a parity, quad, part) and the same memory of the operands as
X (quad, 2K × ring, part) and Y (order of a parity, 2K × ring, part)."""
function ring_band_arrays(fourier_bands::FourierBands, b::Integer, K::Integer)
    nrows, nquads, nbatch = band_matrix_size(fourier_bands.bands[b])
    (; quads, orders, quad_offsets, order_offsets) = fourier_bands.workspace
    # the batch of the matrix: all rings × parts, or only the parts if the rings share the matrix of one of
    # them, which shows in its size; then the rings are the columns
    matrix = fourier_bands.matrices[b]
    matrix_batch = length(matrix) ÷ (nrows * nquads)
    ncolumns = 2K * (nbatch ÷ matrix_batch)
    W = reshape(matrix, nrows, nquads, matrix_batch)
    X = reshape(view(quads, (quad_offsets[b] + 1):(quad_offsets[b] + nquads * 2K * nbatch)), nquads, ncolumns, matrix_batch)
    Y = reshape(view(orders, (order_offsets[b] + 1):(order_offsets[b] + nrows * 2K * nbatch)), nrows, ncolumns, matrix_batch)
    return W, X, Y
end

# linear index of (row, column, batch + 1) in the quads or orders of a band that start at `offset` with `nrows`
# rows, for a transform of K layers (2K columns). The rings of a band are the inner batch dimension, its four
# parts the outer: a part is `nrows * 2K * nrings` further than the one before
@inline ring_band_index(offset, nrows, row, column, batch, K) = offset + row + nrows * (column - 1 + 2 * K * batch)

# The zonal-mean shift of a ring of `nlon` points that starts after `first_point`, in layer k: the sum of
# the four points of its first quad (added as the sum u⁺ + v⁺ for the cosines of the even orders in `fold_points`)
Base.@propagate_inbounds function ring_shift(field_data, first_point, nlon, k)
    half = nlon >> 1
    return (field_data[first_point + 1, k] + field_data[first_point + nlon, k]) +
        (field_data[first_point + half, k] + field_data[first_point + half + 1, k])
end

# The four points of quad q of a ring of `nlon` = N points that starts after `first_point`, in layer k:
# f₁ = f(λ_q) and f₂ = f(λ_{N+1-q}) at λ̄ ± λ'_q, f₃ = f(λ_{N/2+q}) and f₄ = f(λ_{N/2+1-q}) at λ̄ ± (λ'_q + π),
# each less `offset` (a quarter of the zonal-mean shift of the ring, or zero), as what the four parts of the
# matrix are multiplied with: with u± = f₁ ± f₂ and v± = f₃ ± f₄, u⁺ + v⁺ and u⁺ - v⁺ for the cosines of the
# even and of the odd orders, u⁻ + v⁻ and u⁻ - v⁻ for the sines of the even and of the odd orders
Base.@propagate_inbounds function fold_points(field_data, first_point, q, nlon, k, offset)
    half = nlon >> 1
    f₁ = field_data[first_point + q, k] - offset
    f₂ = field_data[first_point + nlon + 1 - q, k] - offset
    f₃ = field_data[first_point + half + q, k] - offset
    f₄ = field_data[first_point + half + 1 - q, k] - offset
    sum_near, difference_near = f₁ + f₂, f₁ - f₂            # u⁺, u⁻ of the pair at λ̄ ± λ'_q
    sum_far, difference_far = f₃ + f₄, f₃ - f₄              # v⁺, v⁻ of the pair at λ̄ ± (λ'_q + π)
    return sum_near + sum_far, sum_near - sum_far, difference_near + difference_far, difference_near - difference_far
end

# The other direction: the four points f₁, ..., f₄ of quad q (as in `fold_points`) from the four parts c^E,
# c^O, s^E, s^O of the results X at `index` (each `part` further than the one before), written or added to
# the field
Base.@propagate_inbounds function unfold_points!(field_data, quads, index, part, first_point, q, nlon, k, add)
    cosines_near = quads[index] + quads[index + part]               # c^E + c^O = C at λ̄ ± λ'_q
    cosines_far = quads[index] - quads[index + part]                # c^E - c^O at λ̄ ± (λ'_q + π): the odd orders change sign
    sines_near = quads[index + 2 * part] + quads[index + 3 * part]  # s^E + s^O = S at λ̄ ± λ'_q
    sines_far = quads[index + 2 * part] - quads[index + 3 * part]   # s^E - s^O at λ̄ ± (λ'_q + π)
    half = nlon >> 1
    point₁ = first_point + q
    point₂ = first_point + nlon + 1 - q
    point₃ = first_point + half + q
    point₄ = first_point + half + 1 - q
    f₁, f₂ = cosines_near + sines_near, cosines_near - sines_near
    f₃, f₄ = cosines_far + sines_far, cosines_far - sines_far
    field_data[point₁, k] = add ? field_data[point₁, k] + f₁ : f₁
    field_data[point₂, k] = add ? field_data[point₂, k] + f₂ : f₂
    field_data[point₃, k] = add ? field_data[point₃, k] + f₃ : f₃
    field_data[point₄, k] = add ? field_data[point₄, k] + f₄ : f₄
    return nothing
end

# GRID TO SPECTRAL, step 1: one thread per (quad, ring) of all bands and layer
@kernel inbounds = true function fold_points_kernel!(
        quads,                      # output, operands X of all bands
        field_data,                 # input, grid points
        quad_rows,                  # (ring, quad) per row
        ring_layout,                # (points, orders, first point north - 1, south - 1 or -1, band, ring index - 1) per ring
        band_layout,                # (quad offset, quads, order offset, orders of a parity, rings) per band
        K,                          # number of layers of this transform
        dft_shift,                  # with the zonal-mean shift?
    )
    row, k = @index(Global, NTuple)
    j = quad_rows[row, 1]
    q = quad_rows[row, 2]
    nlon = ring_layout[j, 1]
    b = ring_layout[j, 5]
    nquads = band_layout[b, 2]
    north_index = ring_band_index(band_layout[b, 1], nquads, q, k, ring_layout[j, 6], K)
    south_index = north_index + nquads * K              # column K + k
    part = nquads * 2 * K * band_layout[b, 5]

    # zeros beyond the quads of the ring (the products read them), and for the southern copy of the ring on
    # the Equator, which is transformed once, as northern ring
    zero_parts = (zero(eltype(quads)), zero(eltype(quads)), zero(eltype(quads)), zero(eltype(quads)))
    north = zero_parts
    south = zero_parts
    if 4 * q <= nlon
        # with the zonal-mean shift a quarter of the shift of the ring off its points
        first_north = ring_layout[j, 3]
        offset = dft_shift ? ring_shift(field_data, first_north, nlon, k) / 4 : zero(eltype(quads))
        north = fold_points(field_data, first_north, q, nlon, k, offset)
        first_south = ring_layout[j, 4]
        if first_south >= 0
            offset = dft_shift ? ring_shift(field_data, first_south, nlon, k) / 4 : zero(eltype(quads))
            south = fold_points(field_data, first_south, q, nlon, k, offset)
        end
    end
    quads[north_index] = north[1]
    quads[north_index + part] = north[2]
    quads[north_index + 2 * part] = north[3]
    quads[north_index + 3 * part] = north[4]
    quads[south_index] = south[1]
    quads[south_index + part] = south[2]
    quads[south_index + 2 * part] = south[3]
    quads[south_index + 3 * part] = south[4]
end

# GRID TO SPECTRAL, step 3: one thread per (order, ring) of all bands and layer, the padding idle
@kernel inbounds = true function rotate_orders_kernel!(
        f_north,                    # output, scratch memory for the Legendre transform, northern rings
        f_south,                    # and southern rings
        orders,                     # input, results Y of all bands
        field_data,                 # input, grid points (for the zonal-mean shift)
        order_rows,                 # (ring, order) per row
        rotation,                   # exp(-imλ̄_j) per row
        ring_layout,                # (points, orders, first point north - 1, south - 1 or -1, band, ring index - 1) per ring
        band_layout,                # (quad offset, quads, order offset, orders of a parity, rings) per band
        K,                          # number of layers of this transform
        dft_shift,                  # with the zonal-mean shift?
    )
    row, k = @index(Global, NTuple)
    j = order_rows[row, 1]
    m = order_rows[row, 2]
    if m <= ring_layout[j, 2]
        b = ring_layout[j, 5]
        nrows = band_layout[b, 4]
        nrings = band_layout[b, 5]
        # row (m - 1) ÷ 2 + 1 of the part of its parity, the sines two parts further than the cosines
        parity = (m - 1) & 1
        north_index = ring_band_index(band_layout[b, 3], nrows, ((m - 1) >> 1) + 1, k, ring_layout[j, 6] + parity * nrings, K)
        south_index = north_index + nrows * K
        sines = nrows * 2 * K * 2 * nrings

        # the sums A of the cosines; with the zonal-mean shift the shift of the ring back onto the order
        # m = 0, times the sum of its row of the matrix (not for the southern copy of the ring on the Equator)
        cosines_north = orders[north_index]
        cosines_south = orders[south_index]
        if dft_shift & (m == 1)
            nlon = ring_layout[j, 1]
            weight = dft_shift_weight(nlon)
            cosines_north += weight * ring_shift(field_data, ring_layout[j, 3], nlon, k)
            first_south = ring_layout[j, 4]
            if first_south >= 0
                cosines_south += weight * ring_shift(field_data, first_south, nlon, k)
            end
        end

        # f̂_m = exp(-imλ̄_j) (A_m - i B_m) with the sums B_m of the sines
        o = rotation[row]
        f_north[m, k, j] = o * Complex(cosines_north, -orders[north_index + sines])
        f_south[m, k, j] = o * Complex(cosines_south, -orders[south_index + sines])
    end
end

# SPECTRAL TO GRID, step 1: one thread per (order, ring) of all bands and layer
@kernel inbounds = true function unrotate_orders_kernel!(
        orders,                     # output, operands Y of all bands
        g_north,                    # input, Legendre-transformed northern rings
        g_south,                    # and southern rings
        order_rows,                 # (ring, order) per row
        rotation,                   # exp(-imλ̄_j) per row
        ring_layout,                # (points, orders, first point north - 1, south - 1 or -1, band, ring index - 1) per ring
        band_layout,                # (quad offset, quads, order offset, orders of a parity, rings) per band
        K,                          # number of layers of this transform
    )
    row, k = @index(Global, NTuple)
    j = order_rows[row, 1]
    m = order_rows[row, 2]
    b = ring_layout[j, 5]
    nrows = band_layout[b, 4]
    nrings = band_layout[b, 5]
    parity = (m - 1) & 1
    north_index = ring_band_index(band_layout[b, 3], nrows, ((m - 1) >> 1) + 1, k, ring_layout[j, 6] + parity * nrings, K)
    south_index = north_index + nrows * K
    sines = nrows * 2 * K * 2 * nrings

    north = zero(eltype(g_north))   # zeros where the ring doesn't have the order: the product reads them
    south = zero(eltype(g_south))
    if m <= ring_layout[j, 2]
        # c_m g̃_m = c_m exp(imλ̄_j) g_m with the factor c_m = 2 of the other half of the spectrum, which the
        # mean and the Nyquist order don't have (c_m = 1)
        nlon = ring_layout[j, 1]
        weight = ifelse((m == 1) | (2 * (m - 1) == nlon), 1, 2)
        o = weight * conj(rotation[row])
        north = o * g_north[m, k, j]
        south = o * g_south[m, k, j]
    end
    # c_m Re g̃_m for the cosines and -c_m Im g̃_m for the sines, so that the products give c^E, c^O and
    # s^E, s^O with S = -Σ_m c_m sin(mλ') Im g̃_m
    orders[north_index] = real(north)
    orders[north_index + sines] = -imag(north)
    orders[south_index] = real(south)
    orders[south_index + sines] = -imag(south)
end

# SPECTRAL TO GRID, step 3: one thread per (quad, ring) of all bands and layer, the padding idle, so that
# every grid point is written by one thread
@kernel inbounds = true function unfold_points_kernel!(
        field_data,                 # output, grid points
        quads,                      # input, results X of all bands
        quad_rows,                  # (ring, quad) per row
        ring_layout,                # (points, orders, first point north - 1, south - 1 or -1, band, ring index - 1) per ring
        band_layout,                # (quad offset, quads, order offset, orders of a parity, rings) per band
        K,                          # number of layers of this transform
        add,                        # accumulate onto `field_data` instead of overwriting it?
    )
    row, k = @index(Global, NTuple)
    j = quad_rows[row, 1]
    q = quad_rows[row, 2]
    nlon = ring_layout[j, 1]
    if 4 * q <= nlon
        b = ring_layout[j, 5]
        nquads = band_layout[b, 2]
        north_index = ring_band_index(band_layout[b, 1], nquads, q, k, ring_layout[j, 6], K)
        south_index = north_index + nquads * K
        part = nquads * 2 * K * band_layout[b, 5]

        unfold_points!(field_data, quads, north_index, part, ring_layout[j, 3], q, nlon, k, add)
        first_south = ring_layout[j, 4]
        if first_south >= 0         # not for the ring on the Equator, it is its own southern ring
            unfold_points!(field_data, quads, south_index, part, first_south, q, nlon, k, add)
        end
    end
end

"""$(TYPEDSIGNATURES)
(Forward) Fourier transform (grid to spectral) as truncated DFT in bands of latitude rings with kernels and
`NNlib.batched_mul!`, see the comment above. Called from `_fourier!` in place of the FFTs with
`S.dft_bands > 0`, with the same arguments and the same result on the orders the Legendre transform reads.
With `S.dft_shift` with the zonal-mean shift, see the comment at the top of the file."""
function _fourier_bands!(                   # GRID TO SPECTRAL
        f_north::AbstractArray{<:Complex, 3},   # Fourier-transformed output
        f_south::AbstractArray{<:Complex, 3},   # and for southern latitudes
        field::AbstractField,                   # gridded input
        S::SpectralTransform,                   # precomputed transform
    )
    (; architecture) = S
    fourier_bands = S.dft_bands
    (; quads, orders, quad_rows, order_rows, rotation, ring_layout, band_layout) = fourier_bands.workspace
    K = size(field, 2)                  # layers of this transform, may be fewer than S.nlayers

    @assert eltype(field) == eltype(S) "Number format of grid $(eltype(field)) and SpectralTransform $(eltype(S)) need to match."
    @boundscheck ismatching(S, field) || throw(DimensionMismatch(S, field))
    @boundscheck K <= fourier_bands.workspace.nlayers || throw(DimensionMismatch(S, field))
    @boundscheck (
        size(f_north) == size(f_south) && size(f_north, 1) == S.nfreq_max &&
            size(f_north, 3) == S.grid.nlat_half && size(f_north, 2) >= K
    ) || throw(DimensionMismatch(S, field))

    launch!(
        architecture, ArrayWorkOrder, (size(quad_rows, 1), K), fold_points_kernel!,
        quads, field.data, quad_rows, ring_layout, band_layout, K, S.dft_shift
    )

    for b in eachindex(fourier_bands.bands)
        W, X, Y = ring_band_arrays(fourier_bands, b, K)
        NNlib.batched_mul!(Y, W, X)
    end

    launch!(
        architecture, ArrayWorkOrder, (size(order_rows, 1), K), rotate_orders_kernel!,
        f_north, f_south, orders, field.data, order_rows, rotation, ring_layout, band_layout, K, S.dft_shift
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
    (; quads, orders, quad_rows, order_rows, rotation, ring_layout, band_layout) = fourier_bands.workspace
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
        architecture, ArrayWorkOrder, (size(quad_rows, 1), K), unfold_points_kernel!,
        field.data, quads, quad_rows, ring_layout, band_layout, K, add
    )
    return nothing
end
