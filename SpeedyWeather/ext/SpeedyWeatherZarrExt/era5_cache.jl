# ERA5 cache: a local Zarr store `<cache>/era5.zarr` that mirrors the public ARCO-ERA5 store (same variable names, shapes and
# chunking: one chunk per variable and hour). A requested hour is copied chunk by chunk from ARCO the first time it is needed
# and only then, so the cache holds just the hours and variables that were asked for and can be extended later.
# Knows nothing about the model, see era5_prepare.jl for what is done with the data.

import SpeedyWeather.Dates: Dates       # not relied on to be imported in SpeedyWeatherZarrExt.jl

const ERA5_ARCO_URL = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
# SpeedyWeather's name for a variable => its name in the ARCO-ERA5 store. Add entries here to read further ERA5 variables.
const ERA5_VARIABLES = Dict(
    :temperature => "temperature",
    :humidity => "specific_humidity",
    :u => "u_component_of_wind",
    :v => "v_component_of_wind",
    :pressure => "surface_pressure",
    :surface_geopotential => "geopotential_at_surface",
    :land_sea_mask => "land_sea_mask",
    :sea_surface_temperature => "sea_surface_temperature",
    :sea_ice_concentration => "sea_ice_cover",
    :snow_depth => "snow_depth",
)
# the four ERA5 (IFS) soil layers, top to bottom
const ERA5_SOIL_TEMPERATURE = ["soil_temperature_level_$l" for l in 1:4]
const ERA5_SOIL_MOISTURE = ["volumetric_soil_water_layer_$l" for l in 1:4]

const ERA5_VARIABLES_3D = [ERA5_VARIABLES[k] for k in (:temperature, :humidity, :u, :v)]
const ERA5_VARIABLES_2D = [
    ERA5_VARIABLES[k] for k in (:pressure, :surface_geopotential, :land_sea_mask, :sea_surface_temperature, :sea_ice_concentration, :snow_depth)
]
const ERA5_VARIABLES_LAND = [ERA5_SOIL_TEMPERATURE; ERA5_SOIL_MOISTURE]
const ERA5_COORDINATES = ["longitude", "latitude", "level"]

"""Default cache directory: `ENV["ERA5_CACHE"]` if set, else `~/.cache/SpeedyWeather`. Never the working directory."""
era5_default_cache() = get(ENV, "ERA5_CACHE", joinpath(homedir(), ".cache", "SpeedyWeather"))
era5_store_path(cache) = joinpath(cache, "era5.zarr")

"""One cached hour: the local Zarr group and the (1-based) index `t` of the hour on the time axis of the store."""
struct ERA5Slice{G}
    group::G
    t::Int
end

"""Variable `name` of the slice as a Float32 array: (lon, lat, level) for the 3D and (lon, lat) for the single-level variables."""
function Base.getindex(slice::ERA5Slice, name::AbstractString)
    z = slice.group[name]
    return Float32.(z[ntuple(_ -> Colon(), ndims(z) - 1)..., slice.t])
end
Base.getindex(slice::ERA5Slice, name::Symbol) = slice[ERA5_VARIABLES[name]]    # by SpeedyWeather's name, e.g. slice[:humidity]
era5_levels(slice::ERA5Slice) = Float32.(slice.group["level"][:])       # [hPa], ascending

"""Index of `dt` on the time axis of the ARCO store, which counts hours since 1900-01-01 (1-based)."""
function era5_time_index(dt::DateTime)
    dt == floor(dt, Dates.Hour) || throw(ArgumentError("ERA5 is hourly, got $dt"))
    return Dates.value(Dates.Hour(dt - DateTime(1900, 1, 1))) + 1
end

# Is the chunk of hour `t` of `z` in the local store? Uses Zarr's chunk key encoding, the one internal of Zarr.jl we depend on.
function is_cached(z, t::Int)
    key = Zarr.citostring(z.metadata.chunk_key_encoding, CartesianIndex(ntuple(_ -> 1, ndims(z) - 1)..., t))
    return Zarr.isinitialized(z.storage, z.path, key)
end

function is_cached(path::AbstractString, variable::AbstractString, t::Int)
    isfile(joinpath(path, ".zgroup")) || return false
    group = zopen(path)
    return haskey(group.arrays, variable) && is_cached(group[variable], t)
end

"""Copy hour `t` (= `dt`) of `variables` from the ARCO-ERA5 store into the local Zarr store at `path`, creating the store and its
arrays on the way. Arrays are created with the shape, chunking, compression and fill value of the source, but only the chunks
of requested hours are ever written."""
function fetch_era5!(path, dt::DateTime, t::Int, variables)
    source = zopen(ERA5_ARCO_URL; consolidated = true)
    valid_start = DateTime(Dates.Date(source.attrs["valid_time_start"][1:10]))
    dt >= valid_start || throw(ArgumentError("$dt is before the start of the ARCO ERA5 record ($valid_start)"))
    # the time axis of the store runs beyond the data (to 2051), later hours are all missing values: the last one is that of ERA5T
    last_hour = DateTime(Dates.Date(source.attrs["valid_time_stop_era5t"][1:10])) + Dates.Hour(23)
    dt <= last_hour || throw(ArgumentError("$dt is after the last hour available in the ARCO ERA5 store ($last_hour)"))
    source["time"][t] == t - 1 || error("unexpected time axis in the ARCO store")

    mkpath(dirname(path))
    group = isfile(joinpath(path, ".zgroup")) ? zopen(path, "w") : zgroup(DirectoryStore(path); attrs = Dict("source" => ERA5_ARCO_URL))
    function create_like(name)          # array of the same layout as the source, nothing written yet
        z = source[name]
        return zcreate(
            eltype(z), group, name, size(z)...; chunks = z.metadata.chunks, compressor = z.metadata.compressor,
            fill_value = z.metadata.fill_value, attrs = Dict("_ARRAY_DIMENSIONS" => z.attrs["_ARRAY_DIMENSIONS"], "units" => get(z.attrs, "units", "")),
        )
    end

    for name in ERA5_COORDINATES        # small, copied once
        haskey(group.arrays, name) || (create_like(name)[:] = source[name][:])
    end
    for name in variables
        local_array = haskey(group.arrays, name) ? group[name] : create_like(name)
        is_cached(local_array, t) && continue
        z = source[name]
        local_array[ntuple(_ -> Colon(), ndims(z) - 1)..., t] = z[ntuple(_ -> Colon(), ndims(z) - 1)..., t]
    end
    return path
end

"""Hour `dt` of `variables` from the local cache `<cache>/era5.zarr`, copied there from ARCO-ERA5 first if not yet cached.
Returns an `ERA5Slice`. Without network access this works for anything already in the cache."""
function get_era5(dt::DateTime, variables; cache = era5_default_cache())
    path, t = era5_store_path(cache), era5_time_index(dt)
    missing_variables = filter(v -> !is_cached(path, v, t), variables)
    isempty(missing_variables) || fetch_era5!(path, dt, t, missing_variables)
    return ERA5Slice(zopen(path, "r"), t)
end

get_era5(dt::DateTime; cache = era5_default_cache()) = get_era5(dt, [ERA5_VARIABLES_3D; ERA5_VARIABLES_2D]; cache)
get_era5_land(dt::DateTime; cache = era5_default_cache()) = get_era5(dt, ERA5_VARIABLES_LAND; cache)
