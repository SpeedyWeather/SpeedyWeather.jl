# The initial condition itself: fetch (cache) -> prepare -> set the variables. Called from initialize!(vars, model), after the ocean,
# sea ice and land components have initialised from their climatologies, so whatever is set here overwrites them.

_step(var) = SpeedyWeather.ArrayDimensions.hastime(var) ? 1 : nothing   # prescribed SST/ice have no step dimension

"""$(TYPEDSIGNATURES)
Initialise a `PrimitiveWet` model from ERA5 at the start time of the simulation, `vars.prognostic.clock.time`, see
[`ERA5InitialCondition`](@ref). Fetches that hour from the ARCO-ERA5 store into the local cache if it is not cached yet."""
function initialize!(vars::Variables, initial_condition::ERA5InitialCondition, model::PrimitiveWet)
    check_era5_initial_condition(initial_condition)                         # fields are mutable, check again

    time = vars.prognostic.clock.time
    cache = isempty(initial_condition.cache) ? era5_default_cache() : initial_condition.cache
    fields = prepare_era5(model, get_era5(time; cache), initial_condition)
    set_era5!(vars, model, fields)

    if initial_condition.land
        land = prepare_era5_land(model, get_era5(time; cache), get_era5_land(time; cache); era5_soil_bottoms = initial_condition.soil_layer_bottoms)
        set_era5_land!(vars, model, land; moisture = initial_condition.soil_moisture)
    end
    return nothing
end

"""$(TYPEDSIGNATURES)
Set atmosphere, sea surface temperature and sea ice concentration from the prepared ERA5 fields `fields` (see `prepare_era5`).
Works with dynamic (`SlabOcean`, `ThermodynamicSeaIce`) and prescribed (`PrescribedOcean`, `PrescribedSeaIce`) ocean and sea ice."""
function set_era5!(vars::Variables, model::PrimitiveWet, fields)
    set!(vars, model; temperature = fields.temperature, humidity = fields.humidity, u = fields.u, v = fields.v, pressure = fields.pressure)
    ocean = vars.prognostic.ocean
    # SST: cap at the freezing temperature if there is a sea-ice model with one, as SlabOcean's own initialisation does
    sst = hasproperty(model, :sea_ice) && hasproperty(model.sea_ice, :freezing_temperature) ? max.(fields.sst, model.sea_ice.freezing_temperature) : fields.sst
    set!(vars, model; sea_surface_temperature = sst, namespace = :ocean, step = _step(ocean.sea_surface_temperature))
    set!(vars, model; sea_ice_concentration = fields.sea_ice, namespace = :ocean, step = _step(ocean.sea_ice_concentration))
    # SST over land: the ocean component's `land_temperature` if it has one; `PrescribedOcean` has not, 285 K is the default of the others
    land_temperature = hasproperty(model.ocean, :land_temperature) ? model.ocean.land_temperature : 285
    SpeedyWeather.mask!(ocean.sea_surface_temperature, model.land_sea_mask, :land; masked_value = land_temperature)
    return nothing
end
