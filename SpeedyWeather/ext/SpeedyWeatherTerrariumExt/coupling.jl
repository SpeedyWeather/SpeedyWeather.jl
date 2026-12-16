"""
$(TYPEDSIGNATURES)

Construct a [`TerrariumLand`](@ref) from a pre-built Terrarium model for usage 
as a SpeedyWeather land model. Based on the SpeedyWeather model type either a 
dry or wet land model is used."""
SpeedyWeather.LandModel(
    spectral_grid::SpectralGrid,
    model::Terrarium.AbstractModel{NF}; kwargs...
) where {NF} =
    TerrariumLand(spectral_grid, model; kwargs...)

"""Terrarium grids discretizing the horizontal with a SpeedyWeather ring grid: a bare
`ColumnRingGrid` (as stored by e.g. a `SoilModel`) or a `LandGrid` whose ground domain is a
`ColumnRingGrid` (as stored by e.g. a `LandModel`). Both forward `rings` and `mask`."""
const RingLandGrid = Union{
    ColumnRingGrid,
    Terrarium.LandGrid{<:Any, <:Any, <:Any, <:Any, <:Any, <:ColumnRingGrid},
}

"""$(TYPEDEF)

Variable dimension for the full Terrarium land state. `allocate` for an
`AbstractVariable{TerrariumVars}` calls `Terrarium.initialize` on `model.land`
so that the entire Terrarium state lives inside SpeedyWeather's `Variables`
container at `vars.prognostic.land.terrarium.state`. Next to it,
`vars.prognostic.land.terrarium.coupling` holds the coupler-defined `Field`s
built from that state by [`coupling_fields`](@ref). The `model.land` must therefore
be an [`AbstractTerrariumLandModel`](@ref)."""
struct TerrariumVars <: SpeedyWeather.AbstractVariableDim end

"""$(TYPEDEF)

Container for the Terrarium land state and the coupler-defined `Field`s derived from it
(see [`coupling_fields`](@ref)), allocated for an `AbstractVariable{TerrariumVars}` at
`vars.prognostic.land.terrarium`. Both are only used by the land component on the host,
which hands the state to Terrarium directly; SpeedyWeather kernels never read them.
Adapting the container therefore yields `nothing`, so that the Terrarium state is not
carried into the kernel arguments whenever the `Variables` are adapted.

Fields:
$(TYPEDFIELDS)"""
struct TerrariumVariables{S, C}
    "Terrarium state variables"
    state::S

    "Coupler-defined Terrarium `Field`s, see [`coupling_fields`](@ref)"
    coupling::C
end

# Do not adapt Terrarium state to GPU in SpeedyWeather kernels
Adapt.adapt_structure(to, ::TerrariumVariables) = nothing

function SpeedyWeather.allocate(::SpeedyWeather.AbstractVariable{TerrariumVars}, model::AbstractModel)
    land = model.land
    # Construct a Terrarium clock with a DateTime placeholder so its time type is
    # DateTime; the actual initial datetime is synced from the SpeedyWeather clock
    # in `initialize!(vars, land, model)` once the user-provided `time` has been
    # written there.
    integrator = Terrarium.initialize(
        land.model;
        inputs = land.inputs,
        clock = Terrarium.Clock(time = SpeedyWeather.DEFAULT_DATE),
        boundary_conditions = land.boundary_conditions,
        fields = land.fields,
    )
    state = integrator.state
    return TerrariumVariables(state, coupling_fields(land, land.model.soil, state))
end

# The Terrarium state (`vars.prognostic.land.terrarium.state`) is moved to the host with Terrarium's own
# `on_architecture`, e.g. when writing restart files, see `WriteVariablesRestartFile`
SpeedyWeather.on_architecture(::SpeedyWeather.CPU, state::Terrarium.StateVariables) =
    Terrarium.on_architecture(Terrarium.CPU(), state)

# ...and so are the coupler-defined `Field`s next to it, see `coupling_fields`
SpeedyWeather.on_architecture(::SpeedyWeather.CPU, field::Terrarium.Field) =
    Terrarium.on_architecture(Terrarium.CPU(), field)

function SpeedyWeather.on_architecture(arch::SpeedyWeather.CPU, vars::TerrariumVariables)
    state = SpeedyWeather.on_architecture(arch, vars.state)
    coupling = map(field -> SpeedyWeather.on_architecture(arch, field), vars.coupling)
    return TerrariumVariables(state, coupling)
end

"""$(TYPEDEF)

Abstract base type for SpeedyWeather land components that delegate land
surface dynamics to a Terrarium land model. Subtypes must provide a
Terrarium model + integrator configuration and a SpeedyWeather
[`LandGeometry`](@ref). The default Terrarium-coupling interface is defined
on this abstract type:

* [`variables`](@ref) declares `vars.prognostic.land.terrarium` (the full
  Terrarium state at `.state` and the coupler-defined `Field`s at `.coupling`,
  see [`coupling_fields`](@ref)) plus thin grid-side mirrors `:soil_temperature` and
  `:soil_moisture` that the rest of SpeedyWeather (radiation, surface
  fluxes, output) reads from.
* [`initialize!`](@ref) initializes the Terrarium timestepper against the
  freshly-allocated state and seeds the soil mirrors.
* [`timestep!`](@ref) pushes SpeedyWeather atmospheric forcings into the
  Terrarium inputs, runs the Terrarium integrator for the duration of the
  SpeedyWeather step in equal sub-steps no longer than `land.Δt` (by default `nothing`:
  one Terrarium step per SpeedyWeather step), so that both clocks stay in sync, and
  copies soil temperatures, moisture and surface fluxes back into the
  SpeedyWeather variables.
"""
abstract type AbstractTerrariumLandModel{NF, TM} <: SpeedyWeather.AbstractLand end

@inline SpeedyWeather.get_nlayers(land::AbstractTerrariumLandModel) = land.geometry.nlayers

"""$(TYPEDSIGNATURES)

Boolean land mask of the underlying Terrarium [`ColumnRingGrid`](@ref). Terrarium
only allocates columns where this mask is `true`, so every Terrarium state field
has length `sum(mask)` (the number of land columns)."""
@inline land_mask(land::AbstractTerrariumLandModel) = land.model.grid.mask.data

"""$(TYPEDSIGNATURES)

Coupler-defined Terrarium `Field`s derived from the Terrarium `state`, stored at
`vars.prognostic.land.terrarium.coupling`. They are built once in `allocate`, where the
state is available, because constructing a computed `Field` from an operation is not
type-stable. `compute!` on them is not type-stable either and fails under Enzyme, so it is
only called in `initialize!`: they must only hold quantities that are constant in time and
must not be recomputed in `timestep!`.

For a soil, this is the porosity of the topmost soil layer, `soil_porosity`, which
[`soil_moisture_capacity!`](@ref) copies into `soil_moisture_capacity`."""
function coupling_fields(land::AbstractTerrariumLandModel, soil::Terrarium.AbstractSoil, state)
    porosity = Terrarium.kernel_operation2D(
        Terrarium.porosity_top, state, land.model.grid,
        Terrarium.get_stratigraphy(soil), Terrarium.get_biogeochemistry(soil),
    )
    return (; soil_porosity = Terrarium.Field(porosity))
end

"""$(TYPEDSIGNATURES)

Boolean land mask (`Field{Bool}`) derived from a SpeedyWeather [`AbstractLandSeaMask`](@ref):
`true` wherever the fractional `land_fraction` exceeds `threshold`. Pass the result to
`Terrarium.ColumnRingGrid` so the Terrarium land columns are derived from the *same*
land-sea mask object the atmospheric model uses, instead of a separately loaded copy. The
default `threshold = 0` makes the Terrarium mask a superset of the SpeedyWeather land, which
is required for consistent coupling (see [`check_mask_consistency`](@ref))."""
land_mask(land_sea_mask::SpeedyWeather.AbstractLandSeaMask; threshold = 0) =
    land_sea_mask.land_fraction .> threshold

"""$(TYPEDSIGNATURES)

Convenience constructor building a Terrarium [`ColumnRingGrid`](@ref) directly from a
SpeedyWeather [`AbstractLandSeaMask`](@ref), so the Terrarium land columns and the
atmospheric land-sea mask share a single source. Equivalent to passing
`land_mask(land_sea_mask; threshold)` as the mask; `threshold` selects the fractional
land cutoff (default `0`, i.e. any land)."""
Terrarium.ColumnRingGrid(
    arch::Terrarium.AbstractArchitecture,
    NF::Type{<:AbstractFloat},
    vertical_coordinate::Terrarium.VerticalCoordinate,
    rings::SpeedyWeather.RingGrids.AbstractGrid,
    land_sea_mask::SpeedyWeather.AbstractLandSeaMask;
    threshold = 0,
) = Terrarium.ColumnRingGrid(arch, NF, vertical_coordinate, rings, land_mask(land_sea_mask; threshold))

"""$(TYPEDSIGNATURES)

Fill the SpeedyWeather soil mirror variables (`soil_temperature`, and `soil_moisture`
if present) with fallback values at every grid point *outside* the Terrarium land mask.
Terrarium only owns the mask points; every other point keeps its allocation value (`0`)
otherwise, which shows up as unphysical 0 K soil temperatures at ocean/coastal cells and
smears into the output."""
function fill_fallback!(vars::Variables, land::AbstractTerrariumLandModel)
    mask = land_mask(land)
    NF = eltype(vars.prognostic.land.soil_temperature)
    st = vars.prognostic.land.soil_temperature.data
    @views st[.!mask, :] .= NF(land.ocean_temperature)
    if haskey(vars.prognostic.land, :soil_moisture)
        sm = vars.prognostic.land.soil_moisture.data
        @views sm[.!mask, :] .= NF(land.ocean_moisture)
    end
    return nothing
end

"""$(TYPEDSIGNATURES)
Compute the porosity of the topmost Terrarium soil layer (`soil_porosity`, see
[`coupling_fields`](@ref)) and copy it into `soil_moisture_capacity`. Terrarium's soil
moisture is a saturation (volumetric water content / porosity), so
`soil_moisture * soil_moisture_capacity` is the volumetric soil water [m³/m³].
The porosity is constant in time, so this is only called from `initialize!`."""
function soil_moisture_capacity!(vars::Variables, land::AbstractTerrariumLandModel)
    haskey(vars.parameterizations.land, :soil_moisture_capacity) || return nothing
    porosity = vars.prognostic.land.terrarium.coupling.soil_porosity
    Terrarium.compute!(porosity)
    RingGrids.copy_unmasked!(
        vars.parameterizations.land.soil_moisture_capacity,
        @view(interior(porosity)[:, 1, 1]), land.mask_indices,
    )
    return nothing
end

"""$(TYPEDSIGNATURES)

Warn if the SpeedyWeather land-sea mask and the Terrarium land mask disagree. Terrarium
allocates a soil column only where its Boolean mask is `true`, whereas SpeedyWeather weights
land fluxes by the fractional `land_fraction`. A grid point with `land_fraction > 0` but no
Terrarium column receives no soil state from Terrarium and hence contributes no
land surface fluxes even though it is (partially) land. A column at
a point with `land_fraction == 0` only wastes compute. The recommended construction is
`mask = land_fraction .> 0` so the Terrarium mask is a superset of the SpeedyWeather land."""
function check_mask_consistency(land::AbstractTerrariumLandModel, land_sea_mask)
    mask = SpeedyWeather.on_architecture(SpeedyWeather.CPU(), land_mask(land))
    land_fraction = SpeedyWeather.on_architecture(SpeedyWeather.CPU(), land_sea_mask.land_fraction.data)

    is_speedy_land = land_fraction .> 0
    orphaned = is_speedy_land .& .!mask         # land in SpeedyWeather, no Terrarium column
    if any(orphaned)
        @warn "Terrarium land mask misses $(count(orphaned)) grid point(s) with " *
            "land_fraction > 0 (max land_fraction = $(maximum(land_fraction[orphaned]))). " *
            "These cells get fallback soil values and contribute zero land surface fluxes. " *
            "Build the Terrarium mask as `land_sea_mask.land_fraction .> 0` to cover all land."
    end

    superfluous = .!is_speedy_land .& mask      # Terrarium column over pure ocean
    if any(superfluous)
        @info "Terrarium allocates $(count(superfluous)) soil column(s) over grid points " *
            "with land_fraction == 0. These are integrated but never coupled back (wasted compute)."
    end
    return nothing
end

# extend the allocation free copies here to work with the Oceananigans Fields as well
@inline SpeedyWeather.RingGrids.copy_unmasked!(
    dest::Terrarium.Oceananigans.AbstractField,
    src::SpeedyWeather.AbstractField,
    indices
) = SpeedyWeather.RingGrids.copy_unmasked!(interior(dest), src, indices)

@inline SpeedyWeather.RingGrids.copy_unmasked!(
    dest::SpeedyWeather.AbstractField,
    src::Terrarium.Oceananigans.AbstractField,
    indices
) = SpeedyWeather.RingGrids.copy_unmasked!(dest, interior(src), indices)

"""$(TYPEDEF)

The canonical [`AbstractTerrariumLandModel`](@ref) implementation for wet
atmospheric models: wraps a full Terrarium land model (soil + surface energy
balance + vegetation) and all the metadata required to construct its initial
state. Pass as `land=` to `PrimitiveWetModel`.

$(TYPEDFIELDS)"""
struct TerrariumLand{
        NF,
        LG <: LandGeometry,
        TM <: Terrarium.AbstractModel{NF},
        BC <: NamedTuple,
        IN <: Terrarium.InputSource,
        IT <: NamedTuple,
        FL <: NamedTuple,
        TT,
        MI,
    } <: AbstractTerrariumLandModel{NF, TM}
    "SpeedyWeather spectral grid"
    spectral_grid::SpectralGrid
    "SpeedyWeather land geometry (a single effective surface layer)"
    geometry::LG
    "Underlying Terrarium land model"
    model::TM
    "Boundary conditions forwarded to `Terrarium.initialize`"
    boundary_conditions::BC
    "Terrarium `InputSource`s forwarded to `Terrarium.initialize`"
    inputs::IN
    "Field initializers forwarded to the on-the-fly `ModelIntegrator`"
    initializers::IT
    "Preconstructed Terrarium fields forwarded to `Terrarium.initialize`"
    fields::FL
    "Maximum Terrarium sub-step (seconds or a `Period`) used to integrate within each SpeedyWeather step, which is split into the fewest equal sub-steps not longer than `Δt`; `nothing` takes a single step of the SpeedyWeather step length"
    Δt::TT
    "Indices of the common land sea mask, used for allocation-free copying between SpeedyWeather and Terrarium"
    mask_indices::MI
    "Fallback soil temperature [K] for grid points outside the Terrarium land mask (ocean-only cells)"
    ocean_temperature::NF
    "Fallback soil moisture (saturation fraction) [1] for grid points outside the Terrarium land mask (ocean-only cells)"
    ocean_moisture::NF
end

# Maximum Terrarium sub-step `Δt` in whole milliseconds, given in seconds or as a `Period`
max_substep_milliseconds(Δt::Period) = Dates.value(Millisecond(Δt))
max_substep_milliseconds(Δt::Real) = round(Int, 1000 * Δt)

# Number of equal Terrarium sub-steps that cover a SpeedyWeather step of length `period` with none longer
# than the maximum sub-step `Δt`; `nothing` takes a single step of length `period`. Counted in whole
# milliseconds, so that e.g. a 10 min sub-step of a 20 min step gives exactly 2 without rounding errors.
terrarium_substeps(::Nothing, period::Millisecond) = 1
terrarium_substeps(Δt, period::Millisecond) = cld(Dates.value(period), max_substep_milliseconds(Δt))

# Integrate the Terrarium land over exactly `period` in equal sub-steps no longer than `Δt`, so that the
# Terrarium clock stays in sync with SpeedyWeather's even if `Δt` does not divide `period`.
function run_terrarium!(integrator::ModelIntegrator, Δt, period::Millisecond)
    start_time = integrator.clock.time
    nsteps = terrarium_substeps(Δt, period)
    Terrarium.run!(integrator; steps = nsteps, Δt = Dates.value(period) / (1000 * nsteps))
    # The clock advances by each sub-step converted to the model's number format, which is rounded
    # unless the sub-step is a whole number of milliseconds, so set the exact end time of the step
    integrator.clock.time = start_time + period
    return integrator
end

# Length of the current SpeedyWeather step for the land: the land time step of `time_stepping`, which for
# `Leapfrog` is Δt/2 on the first two steps, when the clock only advances by Δt/2, and Δt afterwards.
# `clock.Δt` is always the full Δt, so integrating the land over it would run the land clock ahead.
terrarium_period(time_stepping, clock) =
    Millisecond(round(Int, 1000 * SpeedyWeather.time_step(time_stepping, :land, clock)))

"""$(TYPEDSIGNATURES)

Construct a [`TerrariumLand`](@ref) from a Terrarium land model and a
SpeedyWeather spectral grid."""
function TerrariumLand(
        spectral_grid::SpectralGrid,
        model::Terrarium.AbstractModel{NF};
        inputs::Terrarium.InputSource = Terrarium.InputSources(NF),
        boundary_conditions::NamedTuple = (;),
        initializers::NamedTuple = (;),
        fields::NamedTuple = (;),
        Δt = nothing,
        ocean_temperature::Real = 285,
        ocean_moisture::Real = 0,
    ) where {NF}
    ground_grid = Terrarium.ground_domain(model.grid)
    Δz_arr = Terrarium.on_architecture(Terrarium.CPU(), ground_grid.z.Δᵃᵃᶜ)
    # The Oceananigans vertical spacing is an OffsetArray; take the last entry
    # as the layer thickness for the SpeedyWeather LandGeometry. It's not actually used, but
    # we set it here for consistency.
    geometry = LandGeometry(1, NF[Δz_arr[end]])
    # `unmasked_indices` treats `true` as masked-out; `model.grid.mask` is `true` at land
    # points, so invert it to get the indices of the (unmasked) land columns.
    mask_indices = RingGrids.unmasked_indices(.!model.grid.mask)
    Δt = isa(Δt, Number) ? NF(Δt) : Δt
    isnothing(Δt) || max_substep_milliseconds(Δt) > 0 ||
        throw(ArgumentError("The Terrarium sub-step Δt must be at least 1 ms or `nothing`, got Δt = $Δt"))
    return TerrariumLand(
        spectral_grid, geometry, model,
        boundary_conditions, inputs, initializers, fields, Δt, mask_indices,
        NF(ocean_temperature), NF(ocean_moisture),
    )
end

"""$(TYPEDSIGNATURES)

Construct a [`TerrariumLand`](@ref) from a pre-built Terrarium
`ModelIntegrator`. The SpeedyWeather spectral grid is built from the Terrarium
ring grid; extra keyword arguments are forwarded to the `SpectralGrid`
constructor."""
function TerrariumLand(
        integrator::ModelIntegrator{NF, Arch, Grid};
        spectral_grid_kwargs...,
    ) where {NF, Arch, Grid <: RingLandGrid}
    spectral_grid = SpectralGrid(integrator.model.grid.rings; NF, spectral_grid_kwargs...)
    return TerrariumLand(
        spectral_grid, integrator.model;
        initializers = integrator.initializers,
    )
end

function SpeedyWeather.variables(land_model::AbstractTerrariumLandModel{NF, <:Terrarium.SoilModel}) where {NF}
    return (
        # The full Terrarium state, owned by SpeedyWeather's Variables tree.
        SpeedyWeather.PrognosticVariable(
            name = :terrarium, dims = TerrariumVars(),
            namespace = :land, desc = "Terrarium land state",
        ),
        # Thin grid-side mirrors of land state variables so the
        # rest of SpeedyWeather (longwave/shortwave radiation, surface fluxes,
        # output writers) can read them. They are kept in sync from the
        # Terrarium state inside `initialize!` and `timestep!`.
        SpeedyWeather.variables(land_model, land_model.model.soil)...,
    )
end

function SpeedyWeather.variables(land_model::AbstractTerrariumLandModel{NF, <:Terrarium.LandModel}) where {NF}
    return (
        SpeedyWeather.PrognosticVariable(
            name = :terrarium, dims = TerrariumVars(),
            namespace = :land, desc = "Terrarium land state",
        ),
        SpeedyWeather.variables(land_model, land_model.model.soil)...,
        SpeedyWeather.variables(land_model, land_model.model.snow)...,
    )
end

# The soil mirrors are declared on SpeedyWeather's land vertical dimension (like the built-in
# land models), which has a single effective surface layer for Terrarium (see `geometry`),
# so that they are compatible with the layered land output variables.
function SpeedyWeather.variables(::AbstractTerrariumLandModel, ::Terrarium.AbstractSoil)
    return (
        SpeedyWeather.PrognosticVariable(
            name = :soil_temperature, dims = SpeedyWeather.LandXYZ(),
            units = "K", desc = "Soil temperature mirrored from Terrarium",
            namespace = :land,
        ),
        SpeedyWeather.PrognosticVariable(
            name = :soil_moisture, dims = SpeedyWeather.LandXYZ(),
            units = "1", desc = "Soil moisture (saturation fraction) mirrored from Terrarium",
            namespace = :land,
        ),
        SpeedyWeather.ParameterizationVariable(
            name = :soil_moisture_capacity, dims = SpeedyWeather.Grid2D(),
            units = "m³/m³", desc = "Volumetric soil water content of a full layer [m³/m³]: field capacity (bucket models) or porosity (Terrarium)",
            namespace = :land,
        ),
    )
end

function SpeedyWeather.variables(::AbstractTerrariumLandModel, ::Terrarium.AbstractSnow)
    return (
        SpeedyWeather.PrognosticVariable(
            name = :snow_depth, dims = SpeedyWeather.Grid2D(),
            units = "m", desc = "Snow depth water equivalent mirrored from Terrarium",
            namespace = :land,
        ),
    )
end

SpeedyWeather.variables(::AbstractTerrariumLandModel, ::Nothing) = ()

# wet land model
function SpeedyWeather.initialize!(
        vars::Variables,
        land::AbstractTerrariumLandModel,
        model::PrimitiveWetModel,
    )
    state = vars.prognostic.land.terrarium.state
    NF = eltype(vars.prognostic.land.soil_temperature)
    mask = land_mask(land)
    indices = land.mask_indices

    # Sync the Terrarium clock's initial time with the SpeedyWeather clock,
    # which was set from the `time` kwarg of `initialize!(model; time=...)`.
    state.clock.time = vars.prognostic.clock.time

    # initialize the "ModelIntegrator"; the land model's input sources must be passed here, since
    # `Terrarium.initialize!` resets all input fields to their declared defaults before applying sources
    integrator = ModelIntegrator(
        state.clock, land.model, land.inputs,
        state, land.initializers,
    )
    Terrarium.initialize!(integrator)
    # Terrarium releases up to 0.1.10 reset the clock to its zero time in `initialize!`, so sync it again
    state.clock.time = vars.prognostic.clock.time

    Tsoil = interior(state.temperature)[:, 1, end] .+ NF(273.15)
    sat = @view interior(state.saturation_water_ice)[:, 1, end]

    @assert length(mask) == length(vars.prognostic.land.soil_temperature) "Terrarium land mask (length = $(length(mask))) does not span the full SpeedyWeather ring grid (length = $(length(vars.prognostic.land.soil_temperature)))."
    @assert count(mask) == length(Tsoil) "Number of Terrarium land columns (length = $(length(Tsoil))) does not match the number of land points in the mask (count = $(count(mask)))."

    # warn if the Terrarium mask and the SpeedyWeather land-sea mask disagree
    check_mask_consistency(land, model.land_sea_mask)

    # fill ocean/non-Terrarium points with fallback values first, then seed the land columns
    fill_fallback!(vars, land)
    if haskey(vars.prognostic.land, :soil_temperature)
        RingGrids.copy_unmasked!(vars.prognostic.land.soil_temperature, Tsoil, indices)
    end
    if haskey(vars.prognostic.land, :soil_moisture)
        RingGrids.copy_unmasked!(vars.prognostic.land.soil_moisture, sat, indices)
        soil_moisture_capacity!(vars, land)
    end
    if haskey(vars.prognostic.land, :snow_depth)
        RingGrids.copy_unmasked!(vars.prognostic.land.snow_depth, state.snow_water_equivalent, indices)
    end
    # Push albedo only if present in Terrarium state (diagnostic albedo)
    # TODO: implement haskey for Terrarium StateVariables
    if hasproperty(state, :albedo)
        RingGrids.copy_unmasked!(vars.parameterizations.land.albedo, state.albedo, indices)
    end
    return nothing
end

function SpeedyWeather.timestep!(
        vars::Variables,
        land::AbstractTerrariumLandModel,
        model::PrimitiveWetModel,
    )
    state = vars.prognostic.land.terrarium.state
    tmodel = land.model
    consts = tmodel.constants
    NF = eltype(state)
    indices = land.mask_indices
    nlayers = model.spectral_grid.nlayers

    # Atmospheric forcings on the lowest model level / surface
    # choose step dimension depending on atmospheric time stepper
    # and read like parameterization via DummyParameterization
    l = SpeedyWeather.which_prognostic_step(vars.grid.temperature, model.time_stepping, SpeedyWeather.DummyParameterization())
    # Air temperature (K) is the lowest-level temperature lowered to the surface along a dry adiabat
    # (computed by `SurfaceCondition`), so that Tair - Tskin approximates a potential temperature difference
    Tair = vars.parameterizations.surface_air_temperature
    humid = RingGrids.field_view(vars.grid.humidity, :, nlayers, l)
    pres = vars.parameterizations.surface_pressure
    wind = vars.parameterizations.surface_wind_speed
    rain = vars.parameterizations.rain_rate
    snow = vars.parameterizations.snow_rate
    Rsd = vars.parameterizations.surface_shortwave_down
    Rld = vars.parameterizations.surface_longwave_down

    # Push forcings into Terrarium inputs (copy_unmasked! avoids allocations)
    inputs = state.inputs
    RingGrids.copy_unmasked!(inputs.air_temperature, Tair, indices)
    # K -> °C, in place on the interior array. `set!(f, f - c)` would build a lazy Oceananigans
    # `BinaryOperation` and materialize it through the dynamic broadcasting machinery, which
    # Enzyme can only differentiate via runtime generic rules (and gets wrong).
    interior(inputs.air_temperature) .-= NF(273.15)
    RingGrids.copy_unmasked!(inputs.air_pressure, pres, indices)
    RingGrids.copy_unmasked!(inputs.specific_humidity, humid, indices)
    RingGrids.copy_unmasked!(inputs.rainfall, rain, indices)
    RingGrids.copy_unmasked!(inputs.snowfall, snow, indices)
    RingGrids.copy_unmasked!(inputs.windspeed, wind, indices)
    RingGrids.copy_unmasked!(inputs.surface_shortwave_down, Rsd, indices)
    RingGrids.copy_unmasked!(inputs.surface_longwave_down, Rld, indices)

    # Constructing ModelIntegrator is allocation-free: it is an immutable struct
    # of references so no data is copied.
    integrator = ModelIntegrator(
        state.clock, tmodel, land.inputs,
        state, land.initializers,
    )
    period = terrarium_period(model.time_stepping, vars.prognostic.clock)
    run_terrarium!(integrator, land.Δt, period)

    # Push Terrarium output back into SpeedyWeather coupling variables.
    # The Terrarium state itself is mutated in place above and remains in
    # `vars.prognostic.land.terrarium`; the soil mirrors are refreshed so
    # SpeedyWeather radiation / surface flux components see current values.
    # TODO: Use custom kernel to make the conversion from °C → K non-allocating here
    if haskey(vars.prognostic.land, :soil_temperature)
        # Speedy treats the uppermost soil layer as the "skin" (for now) so that's what we copy here
        RingGrids.copy_unmasked!(vars.prognostic.land.soil_temperature, @view(interior(state.skin_temperature)[:, 1, 1]) .+ NF(273.15), indices)
    end
    if haskey(vars.prognostic.land, :soil_moisture)
        RingGrids.copy_unmasked!(vars.prognostic.land.soil_moisture, @view(interior(state.saturation_water_ice)[:, 1, end]), indices)
    end
    if haskey(vars.prognostic.land, :sensible_heat_flux)
        RingGrids.copy_unmasked!(vars.prognostic.land.sensible_heat_flux, @view(interior(state.sensible_heat_flux)[:, 1, 1]), indices)
    end
    if haskey(vars.prognostic.land, :surface_humidity_flux)
        RingGrids.copy_unmasked!(vars.prognostic.land.surface_humidity_flux, @view(interior(state.latent_heat_flux)[:, 1, 1]), indices)
        vars.prognostic.land.surface_humidity_flux.data ./= consts.thermodynamics.latent_heat_vaporization
    end
    if haskey(vars.prognostic.land, :snow_depth)
        RingGrids.copy_unmasked!(vars.prognostic.land.snow_depth, @view(interior(state.snow_water_equivalent)[:, 1, 1]), indices)
    end
    # Push albedo only if present in Terrarium state (diagnostic albedo)
    if hasproperty(state, :albedo)
        RingGrids.copy_unmasked!(vars.parameterizations.land.albedo, @view(interior(state.albedo)[:, 1, 1]), indices)
    end
    return nothing
end

# Dry land model
function SpeedyWeather.initialize!(
        vars::Variables,
        land::TerrariumLand,
        model::PrimitiveDryModel,
    )
    state = vars.prognostic.land.terrarium.state
    NF = eltype(vars.prognostic.land.soil_temperature)
    indices = land.mask_indices

    # Sync the Terrarium clock's initial time with the SpeedyWeather clock,
    # which was set from the `time` kwarg of `initialize!(model; time=...)`.
    state.clock.time = vars.prognostic.clock.time

    # warn if the Terrarium mask and the SpeedyWeather land-sea mask disagree
    check_mask_consistency(land, model.land_sea_mask)

    # fill ocean/non-Terrarium points with fallback values first, then seed the land columns
    fill_fallback!(vars, land)
    RingGrids.copy_unmasked!(vars.prognostic.land.soil_temperature, @view(interior(state.temperature)[:, 1, end]) .+ NF(273.15), indices)
    return nothing
end

function SpeedyWeather.timestep!(
        vars::Variables,
        land::TerrariumLand,
        model::PrimitiveDryModel,
    )
    state = vars.prognostic.land.terrarium.state
    land_model = land.model
    NF = eltype(state)
    mask = land_mask(land)

    # Only air temperature is needed; convert K -> °C.
    # It is the lowest-level temperature lowered to the surface along a dry adiabat
    # (computed by `SurfaceCondition`), so that Tair - Tskin approximates a potential temperature difference
    Tair = vars.parameterizations.surface_air_temperature
    inputs = state.inputs
    RingGrids.copy_unmasked!(inputs.air_temperature, Tair, land.mask_indices)
    interior(inputs.air_temperature) .-= NF(273.15)   # K -> °C, in place (see timestep!)

    # Same reasoning as in TerrariumLand.timestep!: free to construct, empty
    # InputSources(NF) so SpeedyWeather owns the input-update cycle.
    integrator = ModelIntegrator(
        state.clock, land_model, InputSources(NF),
        state, land.initializers,
    )
    period = terrarium_period(model.time_stepping, vars.prognostic.clock)
    run_terrarium!(integrator, land.Δt, period)

    # Surface soil temperature from the bottom of the column (last z-index)
    vars.prognostic.land.soil_temperature[mask, 1] .= @view(interior(state.temperature)[:, 1, end]) .+ NF(273.15)
    return nothing
end
