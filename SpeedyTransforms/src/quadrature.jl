"""
Quadrature over the latitude rings for the forward Legendre transform, passed to [`SpectralTransform`](@ref)
as `quadrature`. A subtype defines `RingGrids.get_quadrature_weights(quadrature, Grid, nlat_half)`, the weights
per latitude ring, pole to pole, that sum up to `2`."""
abstract type AbstractQuadrature end

"""Quadrature weights of the grid, see `RingGrids.get_quadrature_weights`."""
struct GridQuadrature <: AbstractQuadrature end

"""
Equal-area weights of the HEALPix grids corrected to integrate the Legendre polynomials exactly up to
`degree`, see `RingGrids.ring_weights`. Fields are
$(TYPEDFIELDS)"""
@kwdef struct RingWeightsQuadrature <: AbstractQuadrature
    "maximum degree integrated exactly, `nothing` for the default of the grid"
    degree::Union{Nothing, Int} = nothing
end

"""$(TYPEDSIGNATURES)
Quadrature weights of the grid per latitude ring, pole to pole."""
RingGrids.get_quadrature_weights(::GridQuadrature, Grid::Type{<:AbstractGrid}, nlat_half::Integer) =
    get_quadrature_weights(Grid, nlat_half)

"""$(TYPEDSIGNATURES)
Ring weights per latitude ring, pole to pole. Throws an `ArgumentError` for grids outside the HEALPix family."""
function RingGrids.get_quadrature_weights(quadrature::RingWeightsQuadrature, Grid::Type{<:AbstractGrid}, nlat_half::Integer)
    (; degree) = quadrature
    isnothing(degree) && return RingGrids.ring_weights(Grid, nlat_half)
    return RingGrids.ring_weights(Grid, nlat_half; degree)
end

"""$(TYPEDSIGNATURES)
Solid angle ΔΩ_j = 2π w_j / N_j of a grid point on every latitude ring of `Grid` with the weights w_j of
`quadrature`."""
RingGrids.get_solid_angles(quadrature::AbstractQuadrature, Grid::Type{<:AbstractGrid}, nlat_half::Integer) =
    get_quadrature_weights(quadrature, Grid, nlat_half) .* (2π ./ get_nlons(Grid, nlat_half))

# the solid angles of the grid itself, bitwise identical (equal-area grids don't compute them from the weights)
RingGrids.get_solid_angles(::GridQuadrature, Grid::Type{<:AbstractGrid}, nlat_half::Integer) =
    get_solid_angles(Grid, nlat_half)
