export ERA5InitialCondition

"""
Initial conditions from ERA5 reanalysis, fetched on demand from the public ARCO-ERA5 Zarr store
(0.25°, 37 pressure levels, hourly) at the start time of the simulation, `initialize!(model; time = ...)`.
The implementation lives in the Zarr extension, so this needs `using Zarr`. Sets vorticity, divergence,
temperature, humidity and surface pressure, and the sea surface temperature and sea ice
concentration of the ocean and sea ice components. With `land = true` also soil temperature,
soil moisture and snow depth. Currently for `PrimitiveWet` models on any grid of `RingGrids`.

    model = PrimitiveWetModel(spectral_grid; initial_conditions = ERA5InitialCondition())
    simulation = initialize!(model, time = DateTime(2021, 6, 26))

Fields are $(TYPEDFIELDS)"""
mutable struct ERA5InitialCondition <: AbstractInitialConditions
    "[OPTION] directory of the local ERA5 cache (a Zarr store `era5.zarr`), default `ENV[\"ERA5_CACHE\"]` or `~/.cache/SpeedyWeather`"
    cache::String

    "[OPTION] initialise soil temperature, soil moisture and snow depth from ERA5 too?"
    land::Bool

    "[OPTION] soil moisture convention if `land`: `:relative` (ERA5 / field capacity, as the land dynamics use it) or `:volumetric` (raw m³/m³)"
    soil_moisture::Symbol

    "[OPTION] depths of the bottoms of the four ERA5 soil layers [m], fixed in the IFS: 0-7, 7-28, 28-100, 100-289 cm"
    soil_layer_bottoms::Vector{Float64}

    "[OPTION] lapse rate [K/m] to extrapolate temperature below the lowest above-ground ERA5 level, 6.5 K/km as ECMWF"
    lapse_rate::Float64

    "[OPTION] surface pressure: `:consistent` (reduced with ERA5's orography, rebuilt with the model's) or `:raw` (ERA5's as is, for comparison only)"
    surface_pressure::Symbol

    "[OPTION] sample layers at pressures consistent with the model orography (`:model`) or on ERA5's own surfaces (`:era5`)"
    target::Symbol

    "[OPTION] number of sample points per model layer that are averaged"
    nsub::Int

    "[OPTION] layer sample points uniform in σ (`:sigma`) or in ln σ (`:lnp`)"
    weighting::Symbol

    function ERA5InitialCondition(cache, land, soil_moisture, soil_layer_bottoms, lapse_rate, surface_pressure, target, nsub, weighting)
        ic = new(cache, land, soil_moisture, soil_layer_bottoms, lapse_rate, surface_pressure, target, nsub, weighting)
        check_era5_initial_condition(ic)
        return ic
    end
end

"""$(TYPEDSIGNATURES) Keyword constructor of [`ERA5InitialCondition`](@ref), checks the options."""
ERA5InitialCondition(;
    cache = "", land = false, soil_moisture = :relative, soil_layer_bottoms = [0.07, 0.28, 1.0, 2.89], lapse_rate = 6.5e-3,
    surface_pressure = :consistent, target = :model, nsub = 1, weighting = :sigma,
) = ERA5InitialCondition(cache, land, soil_moisture, soil_layer_bottoms, lapse_rate, surface_pressure, target, nsub, weighting)

"""$(TYPEDSIGNATURES) Throw an `ArgumentError` for unknown option values of an `ERA5InitialCondition`."""
function check_era5_initial_condition(ic::ERA5InitialCondition)
    ic.soil_moisture in (:relative, :volumetric) || throw(ArgumentError("soil_moisture must be :relative or :volumetric, got :$(ic.soil_moisture)"))
    ic.surface_pressure in (:consistent, :raw) || throw(ArgumentError("surface_pressure must be :consistent or :raw, got :$(ic.surface_pressure)"))
    ic.target in (:model, :era5) || throw(ArgumentError("target must be :model or :era5, got :$(ic.target)"))
    ic.weighting in (:sigma, :lnp) || throw(ArgumentError("weighting must be :sigma or :lnp, got :$(ic.weighting)"))
    (length(ic.soil_layer_bottoms) == 4 && issorted(ic.soil_layer_bottoms) && ic.soil_layer_bottoms[1] > 0) ||
        throw(ArgumentError("soil_layer_bottoms must be 4 increasing positive depths [m], got $(ic.soil_layer_bottoms)"))
    ic.nsub >= 1 || throw(ArgumentError("nsub must be at least 1, got $(ic.nsub)"))
    ic.lapse_rate > 0 || throw(ArgumentError("lapse_rate must be positive [K/m], got $(ic.lapse_rate)"))
    return nothing
end

ERA5InitialCondition(SG::SpectralGrid; kwargs...) = ERA5InitialCondition(; kwargs...)

"""$(TYPEDSIGNATURES)
Fallback, the implementation for `PrimitiveWet` models is in the Zarr extension: load it with `using Zarr`."""
function initialize!(::Variables, ::ERA5InitialCondition, model::AbstractModel)
    isnothing(Base.get_extension(SpeedyWeather, :SpeedyWeatherZarrExt)) &&
        error("ERA5InitialCondition needs the Zarr extension: run `using Zarr` before initializing the model.")
    throw(ArgumentError("ERA5InitialCondition is only implemented for PrimitiveWet models, got $(typeof(model).name.name)"))
end
