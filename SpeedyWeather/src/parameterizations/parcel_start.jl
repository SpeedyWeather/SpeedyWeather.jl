abstract type AbstractParcelStart <: AbstractParameterization end

export SurfaceParcel, MostUnstableParcel, MixedLayerParcel

"""Lift the Betts-Miller parcel from the lowermost model layer with its temperature and humidity,
as in Frierson (2007). The default for [`BettsMillerConvection`](@ref)."""
struct SurfaceParcel <: AbstractParcelStart end
SurfaceParcel(::SpectralGrid; kwargs...) = SurfaceParcel()
Adapt.@adapt_structure SurfaceParcel

"""Lift the Betts-Miller parcel from the layer with the highest moist static energy
h = cₚT + Φ + Lᵥq (a proxy for the equivalent potential temperature) among the layers with
σ ≥ `σ_search`, i.e. within the lowest ~(1 - σ_search) × surface pressure. Allows convection fed
from above a cold or dry surface layer (elevated convection). The lowermost layer is chosen on ties.
Follows the most unstable (highest θₑ) parcel of the Betts-Miller-Janjić scheme (Janjić, 1994).
Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct MostUnstableParcel{NF} <: AbstractParcelStart
    "[OPTION] Search the layers with σ ≥ σ_search for the most unstable parcel [1]"
    @param σ_search::NF = 0.8 (bounds = 0 .. 1,)
end

Adapt.@adapt_structure MostUnstableParcel
MostUnstableParcel(SG::SpectralGrid; kwargs...) = MostUnstableParcel{SG.NF}(; kwargs...)
MostUnstableParcel(::Type{NF}; kwargs...) where {NF} = MostUnstableParcel{NF}(; kwargs...)

"""Lift the Betts-Miller parcel from the top of a well-mixed layer: the layers with σ ≥ 1 - `depth`
(at least the lowermost layer). The parcel has the σ-thickness weighted mean potential temperature
and specific humidity of these layers, and starts at the topmost of them. The mixed layer is used only
for the ascent: no reference profile is imposed on the layers below the start level.
Follows the launch parcel of the Zhang-McFarlane scheme in CAM7 (option `zmconv_parcel_pbl`, Neale, 2021,
ESCOMP/CAM).
Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef struct MixedLayerParcel{NF} <: AbstractParcelStart
    "[OPTION] σ depth of the mixed layer, e.g. 0.05 ≈ the lowest 50 hPa [1]"
    @param depth::NF = 0.05 (bounds = 0 .. 1,)
end

Adapt.@adapt_structure MixedLayerParcel
MixedLayerParcel(SG::SpectralGrid; kwargs...) = MixedLayerParcel{SG.NF}(; kwargs...)
MixedLayerParcel(::Type{NF}; kwargs...) where {NF} = MixedLayerParcel{NF}(; kwargs...)

"""$(TYPEDSIGNATURES)
Start level `k₀`, temperature [K] and specific humidity [kg/kg] of the parcel lifted in the Betts-Miller
convection in column `ij`. The lowermost layer for `SurfaceParcel`."""
@propagate_inbounds function parcel_start(ij, temp, humid, geopotential, σ, Δσ, ::SurfaceParcel, atmosphere)
    nlayers = length(σ)
    return nlayers, temp[ij, nlayers], humid[ij, nlayers]
end

"""$(TYPEDSIGNATURES)
Start level `k₀`, temperature [K] and specific humidity [kg/kg] of the parcel: the layer with the highest moist
static energy cₚT + Φ + Lᵥq with σ ≥ `σ_search`, the lowermost layer on ties or if no layer is in the search range.
The most unstable parcel as in the Betts-Miller-Janjić scheme (Janjić, 1994; Baldwin et al., 2002) and the default
launch level of the Zhang-McFarlane scheme in CAM (Zhang and McFarlane, 1995)."""
@propagate_inbounds function parcel_start(ij, temp, humid, geopotential, σ, Δσ, parcel::MostUnstableParcel, atmosphere)
    nlayers = length(σ)
    cₚ = atmosphere.heat_capacity
    Lᵥ = atmosphere.latent_heat_condensation

    k₀ = nlayers
    h_max = cₚ * temp[ij, nlayers] + geopotential[ij, nlayers] + Lᵥ * humid[ij, nlayers]
    for k in (nlayers - 1):-1:1                 # fixed trip count, masked to the search range
        h = cₚ * temp[ij, k] + geopotential[ij, k] + Lᵥ * humid[ij, k]
        more_unstable = (σ[k] >= parcel.σ_search) & (h > h_max)
        h_max = ifelse(more_unstable, h, h_max)
        k₀ = ifelse(more_unstable, k, k₀)
    end
    return k₀, temp[ij, k₀], humid[ij, k₀]
end

"""$(TYPEDSIGNATURES)
Start level `k₀` (the topmost layer with σ ≥ 1 - `depth`, at least the lowermost layer), temperature [K] and
specific humidity [kg/kg] of the parcel: σ-thickness weighted means of potential temperature (converted back
to temperature at σ[k₀]) and specific humidity over the mixed layer. `depth` is a parameter of the scheme 
`MixedLayerParcel`. The mixed-layer parcel as in the Zhang-McFarlane scheme in CAM7 (`zmconv_parcel_pbl`, Neale, 2021)."""
@propagate_inbounds function parcel_start(ij, temp, humid, geopotential, σ, Δσ, parcel::MixedLayerParcel, atmosphere)
    nlayers = length(σ)
    NF = eltype(temp)
    (; κ) = atmosphere
    σ_top = 1 - parcel.depth

    k₀ = nlayers
    θ_sum = zero(NF)
    q_sum = zero(NF)
    weight_sum = zero(NF)
    for k in nlayers:-1:1                       # fixed trip count, masked to the mixed layer
        in_mixed_layer = (σ[k] >= σ_top) | (k == nlayers)
        weight = ifelse(in_mixed_layer, Δσ[k], zero(NF))
        θ_sum += weight * temp[ij, k] * σ[k]^(-κ)   # potential temperature wrt surface pressure
        q_sum += weight * humid[ij, k]
        weight_sum += weight
        k₀ = ifelse(in_mixed_layer, k, k₀)
    end
    return k₀, θ_sum / weight_sum * σ[k₀]^κ, q_sum / weight_sum
end
