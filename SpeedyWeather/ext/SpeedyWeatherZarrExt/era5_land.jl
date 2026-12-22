# Land: ERA5 soil temperature, soil moisture and snow -> SpeedyWeather's 2-layer bucket land (LandBucketTemperature,
# LandBucketMoisture, SnowModel). The mapping choices are documented in NOTES.md ("Land").

"""Row k holds the weights (summing to 1) of the four ERA5 soil layers in model layer k, from the overlap of the depth ranges.
`thickness` are the thicknesses of the model's soil layers [m], `era5_bottoms` the depths of the bottoms of the ERA5 layers [m],
which are fixed in the IFS (0-7, 7-28, 28-100, 100-289 cm, see the ERA5 data documentation) and not stored in the ARCO store."""
function soil_layer_weights(thickness, era5_bottoms)
    model_bottoms = cumsum(thickness)
    model_tops = [0.0; model_bottoms[1:(end - 1)]]
    era_tops = [0.0; era5_bottoms[1:(end - 1)]]
    W = [max(0.0, min(model_bottoms[k], era5_bottoms[l]) - max(model_tops[k], era_tops[l])) for k in eachindex(thickness), l in eachindex(era5_bottoms)]
    return W ./ sum(W, dims = 2)
end

"""
Prepare ERA5 land for `model` (a PrimitiveWetModel with `LandModel`): `atmosphere` is the slice from `get_era5` (land-sea mask,
snow depth), `land_slice` the one from `get_era5_land`. Returns `(; soil_temperature, soil_moisture, snow_depth, info)`:
  soil_temperature [K], 2 layers: depth-weighted (layer overlap) means of ERA5's 4 layers on the model's layer thicknesses
  soil_moisture_volumetric [m³/m³], 2 layers: depth-weighted means of ERA5's volumetric soil water, clamped to [0, 1]
  soil_moisture_relative [1], 2 layers: the same divided by the model's `field_capacity`, clamped to [0, 1]
                    (the convention `LandBucketMoisture`'s dynamics document: 1 = field capacity, anything above is removed)
  NOTE SpeedyWeather's own soil-moisture climatology is in the VOLUMETRIC convention (land mean 0.24 against ERA5's 0.22 m³/m³)
  although the dynamics use the relative one, so both are offered, see `set_era5_land!` and NOTES.md.
  snow_depth [m of liquid water equivalent], capped at the model's `snow_depth_cap`
All averaged onto the model grid over ERA5 LAND cells only (lsm > 0.5), cells without land are filled from neighbours
(the caller masks the ocean points as SpeedyWeather does)."""
function prepare_era5_land(model, atmosphere::ERA5Slice, land_slice::ERA5Slice; era5_soil_bottoms = [0.07, 0.28, 1.0, 2.89])
    thickness = Float64.(Array(model.land.geometry.layer_thickness))
    length(thickness) == 2 || throw(ArgumentError("ERA5 land initialisation supports 2 soil layers, the model has $(length(thickness))"))
    W = soil_layer_weights(thickness, era5_soil_bottoms)
    γ = Float64(model.land.thermodynamics.field_capacity)
    cap = Float64(model.land.snow.snow_depth_cap)

    native = era5_grid(atmosphere)
    rd(slice, v) = Float64.(slice[v][:, native.rows])           # drop pole rows, as for the atmosphere
    land = rd(atmosphere, ERA5_VARIABLES[:land_sea_mask]) .> 0.5
    snow = rd(atmosphere, ERA5_VARIABLES[:snow_depth])
    stl = [rd(land_slice, name) for name in ERA5_SOIL_TEMPERATURE]
    swvl = [rd(land_slice, name) for name in ERA5_SOIL_MOISTURE]

    landonly(a) = ifelse.(land, a, NaN)
    layer(f, k) = sum(W[k, l] .* f[l] for l in 1:4)             # depth-weighted mean of ERA5 layers for model layer k
    to_model(a) = vec(masked_to_model(model, native, landonly(a)).data)

    T = hcat((to_model(layer(stl, k)) for k in 1:2)...)         # (npoints, 2 layers)
    Mvol = hcat((to_model(layer(swvl, k)) for k in 1:2)...)
    S = min.(to_model(snow), cap)
    info = (;
        soil_layer_weights = W, field_capacity = γ, snow_cap = cap,
        relative_moisture_unclamped_max = maximum(Mvol) / γ,
    )
    field(a) = Field(Float32.(a), model.spectral_grid.grid)
    return (;
        soil_temperature = field(T), soil_moisture_volumetric = field(clamp.(Mvol, 0, 1)), soil_moisture_relative = field(clamp.(Mvol ./ γ, 0, 1)),
        snow_depth = field(S), info,
    )
end

# Only the first step is set: Leapfrog's initialize! copies it to the second one before the first time step (initialize!(simulation))

"""
Overwrite SpeedyWeather's land climatology (soil temperature, soil moisture, snow = 0) in `vars` by the ERA5 values `land`
from `prepare_era5_land`. `temperature` and `snow` are `true`/`false`; `moisture` is `:relative` (ERA5 / field capacity, the dynamics'
convention), `:volumetric` (raw m³/m³, the convention of SpeedyWeather's own climatology) or `false`. Anything switched off stays
on climatology.
Points that are entirely ocean get SpeedyWeather's own ocean values, as its own initialisation does."""
function set_era5_land!(vars, model, land; temperature = true, moisture = :relative, snow = true)
    land_variables = vars.prognostic.land
    if temperature
        set!(vars, model; soil_temperature = land.soil_temperature, namespace = :land, step = _step(land_variables.soil_temperature))
        SpeedyWeather.mask!(land_variables.soil_temperature, model.land_sea_mask, :ocean; masked_value = model.land.temperature.ocean_temperature)
    end
    if moisture !== false
        moisture in (:relative, :volumetric) || throw(ArgumentError("moisture must be :relative, :volumetric or false, got $moisture"))
        set!(vars, model; soil_moisture = moisture == :relative ? land.soil_moisture_relative : land.soil_moisture_volumetric, namespace = :land, step = _step(land_variables.soil_moisture))
        SpeedyWeather.mask!(land_variables.soil_moisture, model.land_sea_mask, :ocean; masked_value = model.land.soil_moisture.ocean_moisture)
    end
    if snow
        set!(vars, model; snow_depth = land.snow_depth, namespace = :land, step = _step(land_variables.snow_depth))
        SpeedyWeather.mask!(land_variables.snow_depth, model.land_sea_mask, :ocean; masked_value = 0)
    end
    return nothing
end
