# CASES: the dynamical-core tests. A case gives the model (from a spectral grid and a spectral
# transform, both built by `run.jl` from the variant, and the snapshot interval: the model stores
# snapshots with an `ArrayOutput`), the default length, the snapshot interval and the fields taken
# from every snapshot. Shared by all variants.

"""The current time step of a grid variable on the host (npoints × layers, or npoints)."""
current_step(field) = selectdim(Array(field.data), ndims(field.data), size(field.data, ndims(field.data)))

"""Snapshot fields of the Jablonowski-Williamson case from the grid variables `grid` of one stored
snapshot, exactly the model's Float32 values: the logarithm of surface pressure, and vorticity
(times the radius, as in the model during a run) and temperature of the lowest layer. `fields` in
the case lists their names and scales."""
function jablonowski_williamson_fields(grid)
    return (
        Vector(current_step(grid.pressure)),
        Vector(current_step(grid.vorticity)[:, end]),
        Vector(current_step(grid.temperature)[:, end]),
    )
end

"""The model of the Jablonowski-Williamson case, storing its grid variables every `snapshot_interval`
in memory (`ArrayOutput`), which also sets the time step to divide that interval."""
jablonowski_williamson_model(spectral_grid, spectral_transform, snapshot_interval) = PrimitiveDryModel(
    spectral_grid;
    orography = ZonalRidge(spectral_grid),
    initial_conditions = (;
        vordiv = ZonalWind(spectral_grid),
        temperature = JablonowskiTemperature(spectral_grid),
        pressure = ConstantPressure(spectral_grid),
    ),
    dynamics_only = true,
    spectral_transform,
    output = ArrayOutput(interval = snapshot_interval, groups = (:grid,)),
    feedback = nothing,
)

const CASES = Dict(
    "jw" => (;
        description = "Jablonowski-Williamson baroclinic wave: PrimitiveDryModel, dynamics only, ZonalWind, " *
            "JablonowskiTemperature, ConstantPressure, ZonalRidge orography (adapted from docs/src/examples_3D.md, " *
            "default octahedral Gaussian grid)",
        model = jablonowski_williamson_model,
        days = 15,
        snapshot_interval = Dates.Day(1),
        snapshot = jablonowski_williamson_fields,
        # scale: divide the stored value by it to get the field in its units
        fields = (model) -> [
            Dict("name" => "pressure", "description" => "logarithm of surface pressure", "units" => "log(Pa)", "layer" => nothing, "scale" => 1.0),
            Dict(
                "name" => "vorticity", "description" => "relative vorticity of the lowest layer, stored times the radius (the model's scaling during a run)",
                "units" => "1/s", "layer" => model.spectral_grid.nlayers, "scale" => Float64(model.planet.radius),
            ),
            Dict("name" => "temperature", "description" => "temperature of the lowest layer", "units" => "K", "layer" => model.spectral_grid.nlayers, "scale" => 1.0),
        ],
    ),
)
