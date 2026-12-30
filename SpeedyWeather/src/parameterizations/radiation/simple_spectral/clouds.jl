export SimpleSpectralCloudOptics

"""Grey optical properties of clouds in [`SimpleSpectralRadiation`](@ref), the same at every wavenumber
and for liquid and ice, as in RTE-RRTMGP's Simple Spectral Model. $(TYPEDFIELDS)"""
@parameterized @kwdef struct SimpleSpectralCloudOptics{NF} <: AbstractModelComponent
    "[OPTION] Longwave absorption per cloud water path [m²/kg]"
    @param longwave_absorption::NF = 50 (bounds = Nonnegative,)

    "[OPTION] Shortwave extinction per cloud water path [m²/kg]"
    @param shortwave_extinction::NF = 100 (bounds = Positive,)

    "[OPTION] Shortwave single-scattering albedo [1]"
    @param scattering_albedo::NF = 0.9999 (bounds = 0 .. 1,)

    "[OPTION] Shortwave asymmetry factor [1]"
    @param asymmetry::NF = 0.85 (bounds = 0 .. 1,)
end

Adapt.@adapt_structure SimpleSpectralCloudOptics
SimpleSpectralCloudOptics(SG::SpectralGrid; kwargs...) = SimpleSpectralCloudOptics{SG.NF}(; kwargs...)

"""$(TYPEDSIGNATURES)
In-cloud water path [kg/m²] of a cloud that reflects a fraction `albedo` of diffuse shortwave radiation, given its `optics`.
Without absorption the two-stream albedo is `γτ/(1 + γτ)` with `γ = 3/4 (1 - g)`, solved here for the water path `τ/k`."""
@inline function albedo_to_water_path(albedo, optics::SimpleSpectralCloudOptics)
    (; shortwave_extinction, asymmetry) = optics
    a = clamp(albedo, zero(albedo), oftype(albedo, 0.99))   # albedo -> 1 needs an infinite water path
    return 4a / (3 * (1 - a) * (1 - asymmetry) * shortwave_extinction)
end

# A region is the `fraction` of a column covered by a cloud in layers `top:bottom`, whose water is
# `water_ratio` times the mass of air [kg/kg]. Clear sky has no water.
"""$(TYPEDSIGNATURES) Cloud water path [kg/m²] of layer `k` with mass `air` [kg/m²] in a `region` of the column."""
@inline cloud_water_path(k::Integer, region::NamedTuple, air) =
    ifelse(region.top <= k <= region.bottom, region.water_ratio * air, zero(air))

"""$(TYPEDSIGNATURES)
Translate the cloud properties returned by `clouds!` (any `AbstractShortwaveClouds`, e.g. [`DiagnosticClouds`](@ref))
into three regions, clear sky, cloud and stratocumulus, for which radiative transfer is solved independently:

- cloud: `cloud_cover`, in all layers from `cloud_top` to `cloud_base`,
- stratocumulus: `stratocumulus_cover` in the layer below the `cloud_base`, limited to the area not covered by cloud.

The scheme prescribes the albedo of clouds, not their water. The water path is therefore diagnosed
such that clouds have that albedo, see [`albedo_to_water_path`](@ref), and distributed in proportion to the mass of the layers.
The same water then absorbs longwave radiation."""
@propagate_inbounds function cloud_regions(ij, clouds, optics::SimpleSpectralCloudOptics, pₛ, model)
    NF = typeof(optics.asymmetry)
    coord = model.geometry.vertical_coordinates
    nlayers = model.geometry.nlayers
    g = model.planet.gravity

    # cloud_top is stored as float (integer-valued), nlayers + 1 = no cloud
    top = unsafe_trunc(Int, clouds.cloud_top)
    bottom = Int(clouds.cloud_base)
    has_cloud = 1 <= top <= bottom
    top = ifelse(has_cloud, top, bottom)            # always valid layers, but only used with fraction > 0
    cloud_fraction = ifelse(has_cloud, clamp(convert(NF, clouds.cloud_cover), zero(NF), one(NF)), zero(NF))
    air = (pressure_below(bottom, pₛ, coord) - pressure_above(top, pₛ, coord)) / g
    cloud = (;
        fraction = cloud_fraction, top, bottom,
        water_ratio = convert(NF, albedo_to_water_path(convert(NF, clouds.cloud_albedo), optics) / air),
    )

    layer = min(bottom + 1, nlayers)
    stratocumulus_fraction = clamp(convert(NF, clouds.stratocumulus_cover), zero(NF), 1 - cloud_fraction)
    air = pressure_thickness(layer, pₛ, coord) / g
    stratocumulus = (;
        fraction = stratocumulus_fraction, top = layer, bottom = layer,
        water_ratio = convert(NF, albedo_to_water_path(convert(NF, clouds.stratocumulus_albedo), optics) / air),
    )

    clear_sky = (; fraction = 1 - cloud_fraction - stratocumulus_fraction, top = 1, bottom = 0, water_ratio = zero(NF))
    return (clear_sky, cloud, stratocumulus)
end
