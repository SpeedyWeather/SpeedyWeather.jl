abstract type AbstractOutput <: AbstractModelComponent end
abstract type AbstractOutputVariable <: AbstractModelComponent end

# CF time coordinates use hours relative to an epoch with the precision of the model clock.
cf_time_units(origin) = "hours since " * Dates.format(origin, Dates.dateformat"yyyy-mm-dd HH:MM:SS.sss")

# default number format for output
const DEFAULT_OUTPUT_NF = Float32
const DEFAULT_OUTPUT_INTERVAL = Hour(6)
const OUTPUT_VARIABLES_DICT = Dict{Symbol, AbstractOutputVariable}
OutputVariablesDict() = OUTPUT_VARIABLES_DICT()

# defaults for missing value, compression and keepbits of output variables
# are defined in the OutputVariables module, e.g. `OutputVariables.DEFAULT_KEEPBITS`

"""$(TYPEDSIGNATURES)
Add `outputvariables` to a dictionary defining the variables subject to NetCDF output."""
function add!(D::OUTPUT_VARIABLES_DICT, outputvariables::AbstractOutputVariable...)
    for outputvariable in outputvariables   # loop over all variables in arguments
        key = Symbol(outputvariable.name)   # use name as key::Symbol
        D[key] = outputvariable
    end
    return D
end

"""$(TYPEDSIGNATURES)
Add `outputvariables` to the dictionary in `output::NetCDFOutput`, i.e. at `output.variables`."""
function add!(output::AbstractOutput, outputvariables::AbstractOutputVariable...)
    add!(output.variables, outputvariables...)
    return output
end

"""$(TYPEDSIGNATURES)
Add `outputvariables` to the dictionary in `output::NetCDFOutput` of `model`, i.e. at `model.output.variables`."""
function add!(model::AbstractModel, outputvariables::AbstractOutputVariable...)
    add!(model.output, outputvariables...)
    return model.output
end

# also allow for tuples by splatting, similar to add!(::AbstractModel, ::Tuple)
add!(output::AbstractOutput, tuple::Tuple) = add!(output, tuple...)

# adding several tuples adds one after another
function add!(output::AbstractOutput, tuples::Tuple...)
    for tuple in tuples
        add!(output, tuple)
    end
    return output
end

"""$(TYPEDSIGNATURES)
Delete output variables from `output` by their (short name) (Symbol or String), corresponding
to the keys in the dictionary."""
function Base.delete!(output::AbstractOutput, keys::Union{String, Symbol}...)
    for key in keys
        delete!(output.variables, Symbol(key))
    end
    return output
end

"""$(TYPEDSIGNATURES)
Add default variables to output for a `Barotropic` model: Vorticity, zonal and meridional velocity."""
function add_default!(
        output_variables::OUTPUT_VARIABLES_DICT,
        Model::Type{<:Barotropic},
    )
    return add!(output_variables, OutputVariables.Vorticity(), OutputVariables.ZonalVelocity(), OutputVariables.MeridionalVelocity())
end

"""$(TYPEDSIGNATURES)
Add default variables to output for a `ShallowWater` model, same as for a `Barotropic` model but also
the interface displacement."""
function add_default!(
        variables::Dict{Symbol, AbstractOutputVariable},
        Model::Type{<:ShallowWater},
    )
    add_default!(variables, Barotropic)
    return add!(variables, OutputVariables.InterfaceDisplacement())
end

"""$(TYPEDSIGNATURES)
Add default variables to output for a `PrimitiveDry` model, same as for a `Barotropic` model but also
the surface pressure and temperature."""
function add_default!(
        variables::Dict{Symbol, AbstractOutputVariable},
        Model::Type{<:PrimitiveDry},
    )
    add_default!(variables, Barotropic)
    return add!(variables, OutputVariables.MeanSeaLevelPressure(), OutputVariables.Temperature())
end

"""$(TYPEDSIGNATURES)
Add default variables to output for a `PrimitiveWet` model, same as for a `PrimitiveDry` model but also
the specific humidity."""
function add_default!(
        variables::Dict{Symbol, AbstractOutputVariable},
        Model::Type{<:PrimitiveWet},
    )
    add_default!(variables, PrimitiveDry)
    return add!(variables, OutputVariables.Humidity())
end

"""$(TYPEDSIGNATURES)
Allocate the scratch fields of a gridded output writer on `output_grid`, which is on the
model's architecture so that interpolation and post-processing run where the model runs:
`land_fraction`, `field2D`, `field3D` (`nlayers`) and `field3Dland` (`nlayers_soil`), all in
`output_NF`. Also returns their host (CPU) copies `host2D`, `host3D`, `host3Dland` that the
data is copied into for writing. On CPU these are the very same objects, so no copy is made.
Returned as a NamedTuple to be splatted into the writer's keyword constructor."""
function output_scratch_fields(
        output_NF::Type{<:AbstractFloat},
        output_grid::AbstractGrid,
        nlayers::Integer,
        nlayers_soil::Integer,
    )
    land_fraction = Field(output_NF, output_grid)       # to mask or scale quantity by whole cell fraction to ocean/land area fraction
    field2D = Field(output_NF, output_grid)
    field3D = Field(output_NF, output_grid, nlayers)
    field3Dland = Field(output_NF, output_grid, nlayers_soil)
    host2D, host3D, host3Dland = host_field(field2D), host_field(field3D), host_field(field3Dland)
    return (; land_fraction, field2D, field3D, field3Dland, host2D, host3D, host3Dland)
end

"""$(TYPEDSIGNATURES)
Host (CPU) equivalent of `field` to write from: `field` itself if it already is on the CPU,
otherwise a newly allocated copy on the CPU."""
host_field(field::AbstractField) = ismatching(CPU(), field.data) ? field : on_architecture(CPU(), field)

"""$(TYPEDSIGNATURES)
Scratch field on the output grid (on the model's architecture) to interpolate `variable`
into, and its host (CPU) equivalent to write from, see [`output_scratch_fields`](@ref)."""
function scratch_fields(output::AbstractOutput, variable::AbstractOutputVariable)
    OutputVariables.is3D(variable) || return output.field2D, output.host2D
    OutputVariables.is_land(variable) && return output.field3Dland, output.host3Dland
    return output.field3D, output.host3D
end

"""$(TYPEDSIGNATURES)
Move `src` (a field on the model grid and the model's architecture) onto the output grid of
`output`, writing into `dest` (on the model's architecture too). Interpolates with
`output.interpolator`, or copies straight over when `output.interpolator === nothing`, i.e.
when the output grid already is the model grid and `output` was constructed without an
interpolator (see [`HEALPixOutput`](@ref) for a simulation that already runs on the output's
HEALPix grid). Compiled with Reactant if not already inside compiled code (`@maybe_jit`)."""
function interpolate_output!(output::AbstractOutput, dest::AbstractField, src::AbstractField)
    if isnothing(output.interpolator)
        # No interpolator: the output grid is the model grid, copy straight over
        fields_match(dest, src) || throw(DimensionMismatch(dest, src))
        copyto!(dest.data, src.data)
    else
        @maybe_jit architecture(dest) RingGrids.interpolate!(dest, src, output.interpolator)
    end
    return dest
end

"""$(TYPEDSIGNATURES)
Write `field` (on the output grid and the model's architecture) of `variable` into `output`:
copy it into its `host` equivalent (no-op on CPU where `host === field`), round its
mantissa bits for compression if `variable` has `keepbits` (on the host, as rounding is
cheap there, NaNs are kept, see [`round_mantissa!`](@ref)) and write via the
backend-specific [`write_array!`](@ref)."""
function write_output!(
        output::AbstractOutput,
        variable::AbstractOutputVariable,
        field::AbstractField,
        host::AbstractField,
    )
    host === field || copyto!(host.data, field.data)     # device to host
    if hasproperty(variable, :keepbits)                  # round mantissabits for compression
        round_mantissa!(host.data, variable.keepbits)
    end
    write_array!(output, variable, host)
    return nothing
end

"""$(TYPEDSIGNATURES)
Round the mantissa of every element of `x` in-place to `keepbits` bits for compression
(IEEE round to nearest, tie to even, as `BitInformation.round!`) but write NaNs as `NaN`.
The rounding adds half a unit in the last place to the bit pattern, which for a NaN with
trailing payload bits set carries into the exponent and sign bits, turning it into ±0 or
±Inf: the NaN `0x7fffffff` that CUDA arithmetic produces (e.g. a masked value after the
interpolation onto the output grid on the GPU) would be written as -0, and even `NaN32`
itself becomes -0 for `keepbits = 0`."""
function round_mantissa!(x::AbstractArray{T}, keepbits::Integer) where {T <: Base.IEEEFloat}
    nan = T(NaN)
    @inbounds for i in eachindex(x)
        xᵢ = x[i]
        x[i] = ifelse(isnan(xᵢ), nan, round(xᵢ, keepbits))
    end
    return x
end

function set!(output::AbstractOutput; active, reset_path = true)
    output.active = active
    if reset_path
        output.run_folder = ""
        output.run_path = ""
    end
    return nothing
end

# fallback for nothing output
set!(::Nothing; active, reset_path = true) = nothing

# fallback for nothing output
initialize!(::Nothing, ::Union{AbstractFeedback, Nothing}, ::Variables, ::AbstractModel) = nothing

# in case of no output nothing to close
Base.close(::Nothing) = nothing

"""$(TYPEDSIGNATURES)
Writes the variables from `vars` of time step `i` at time `time` into `output.netcdf_file`.
Simply escapes for no netcdf output or if output shouldn't be written on this time step.
Interpolates onto output grid and resolution as specified in `output`, converts to output
number format, truncates the mantissa for higher compression and applies lossless compression."""
function output!(output::AbstractOutput, simulation::AbstractSimulation)
    (; clock) = simulation.variables.prognostic
    do_output!(output.core, clock, output) || return nothing   # decide whether to output this time step

    (; clock) = simulation.variables.prognostic
    output!(output, clock.time)                         # increase counter, write time
    output!(output, output.variables, simulation)       # write variables
    reset_diagnostics!(simulation)                      # so that diagnostics are taken over the output interval
    return output
end

# fallback for nothing output
function output!(::Nothing, ::AbstractSimulation)
    return nothing
end

"""$(TYPEDSIGNATURES)
Loop over every variable in `output.variables` to call the respective `output!` method
to write into the `output.netcdf_file`."""
function output!(
        output::AbstractOutput,
        output_variables::OUTPUT_VARIABLES_DICT,
        simulation::AbstractSimulation,
    )
    for var in values(output_variables)
        output!(output, var, simulation)
    end
    return
end

"""$(TYPEDSIGNATURES)
Output a `variable` into `output`. Interpolates onto the output grid and resolution
as specified in `output`. Method used for all output variables `<: AbstractOutputVariable`
with dispatch over the second argument. Interpolates, scales, custom transform,
bitrounding and writes via the backend-specific [`write_array!`](@ref)."""
function output!(
        output::AbstractOutput,
        variable::AbstractOutputVariable,
        simulation::AbstractSimulation,
    )
    # escape immediately after first call if variable doesn't have a time dimension
    ~OutputVariables.hastime(variable) && output.output_counter > 1 && return nothing

    # silently escape early if variable is not defined in the simulation
    OutputVariables.exists_in_simulation(variable, simulation) || return nothing

    # scratch field to compute into (on the model's architecture) and its host equivalent
    field, host = scratch_fields(output, variable)

    # everything but the I/O (write_output!), compiled with Reactant in case it's used
    # the `@maybe_jit` here is just a fallback in case this is called output of the regular output
    @maybe_jit architecture(field) interpolate_output!(field, output, variable, simulation)
    write_output!(output, variable, field, host)    # to host, round and write
    return nothing
end

"""$(TYPEDSIGNATURES)
Compute output `variable` of `simulation` on the output grid of `output` into `field`
(on the model's architecture): everything to output a variable but the I/O. Picks the
variable (and its time step) from `simulation` via `OutputVariables.path`, interpolates it
onto the output's vertical layers and horizontally onto the output grid, then unscales,
transforms and scales it by the land/ocean fraction if `variable` defines so. Extend this
for output variables that need a custom computation (e.g. mean sea-level pressure); with
Reactant all output variables are compiled into one program, so this has to be traceable
(no I/O, no decisions on the values of arrays). Returns `field`."""
function interpolate_output!(
        field::AbstractField,
        output::AbstractOutput,
        variable::AbstractOutputVariable,
        simulation::AbstractSimulation,
    )
    ori = OutputVariables.path(variable, simulation)    # original array as in simulation
    ts = simulation.model.time_stepping

    # decide on existence of step dimension by comparing dimensionality
    has_step = (OutputVariables.is3D(variable) && ndims(ori) == 3) ||   # 2D/3D variables have 1/2 array dimensions respectively
        (OutputVariables.is2D(variable) && ndims(ori) == 2)     # as the horizontal dim is unravelled, then +1 for step
    ori = has_step ? get_prognostic_step(ori, ts, output) : ori

    # interpolate onto the output's vertical layers (no-op on ModelLayers), on the model
    # grid and the model's architecture, i.e. before the horizontal interpolation
    ori = interpolate_layers!(output_layers(output), ori, variable, simulation)

    # interpolate onto the output grid, and post-process below, on the model's architecture
    interpolate_output!(output, field, ori)

    # unscale if variable.unscale == true and exists
    if hasproperty(variable, :unscale)
        if variable.unscale
            unscale!(field, simulation.variables.prognostic.scale[])
        end
    end

    if hasproperty(variable, :transform)    # transform (e.g. scale, offset, exp, etc) if defined
        @. field = variable.transform(field)
    end

    # scale variable by ocean/land fraction, e.g. sea ice concentration of 50% in cell that's 50% ocean becomes 25%
    if hasproperty(output, :land_fraction)
        if hasproperty(variable, :ocean_fraction) && variable.ocean_fraction
            @. field .*= (1 - output.land_fraction)
        elseif hasproperty(variable, :land_fraction) && variable.land_fraction
            @. field .*= output.land_fraction
        end
    end

    return field
end

function finalize!(
        output::AbstractOutput,
        simulation::AbstractSimulation,
    )
    if output.active    # only finalize if active otherwise output.netcdf_file is nothing
        for var in values(output.variables)
            finalize!(output, var, simulation)
        end
    end
    return close(output)
end

finalize!(::Nothing, ::AbstractSimulation) = nothing

# default finalize method for output variables
function finalize!(
        output::AbstractOutput,
        var::AbstractOutputVariable,
        args...
    )
    # do nothing unless finalize! is defined for var <: AbstractOutputVariable
    return nothing
end

"""$(TYPEDSIGNATURES)
Checks existing folders in `path` and determine `run_number`by counting up.
E.g. if folder `run_0001` exists then `run_number` is 2.
Does not create a folder for the returned run id."""
function determine_run_folder!(output::AbstractOutput)
    (; run_prefix, id, run_digits) = output
    fmt = Printf.Format("%0$(run_digits)d")

    if !output.overwrite    # if not overwrite determine the next run number
        # try current run folder name, reset run number to 1
        output.run_number = 1
        run_folder = run_folder_name(run_prefix, id, output.run_number; fmt)
        while run_folder in readdir(output.path)    # if run folder already exists, increase run_number
            output.run_number += 1
            run_folder = run_folder_name(run_prefix, id, output.run_number; fmt)
        end
    end # else use the run_number exactly as specified in output.run_number

    return output.run_folder = run_folder_name(run_prefix, id, output.run_number; fmt)
end

"""$(TYPEDSIGNATURES)
Creates a new folder `prefix_id_number` with the identification `id`. Also returns the full path
`run_path` of that folder."""
function create_run_folder!(output::AbstractOutput)
    run_path = joinpath(output.path, output.run_folder)

    # actually create the folder
    # unless overwrite is true and the folder exists
    # otherwise throws an error if the folder already exists
    (output.overwrite && isdir(run_path)) || mkdir(run_path)
    return output.run_path = run_path
end

"""$(TYPEDSIGNATURES)
Concatenate the run folder name from `prefix`, `id` and `number` to
e.g. "run_0001" or "run_shallow_convection_0001"."""
function run_folder_name(prefix::String, id::String, number::Int; fmt = Printf.Format("%04d"))
    number_fmt = Printf.format(fmt, number)
    length(id) == 0 && return join((prefix, number_fmt), "_")   # otherwise "run__0001" with double underscore
    return join((prefix, id, number_fmt), "_")
end

"""$(TYPEDSIGNATURES)
Returns the full path of the output file after it was created."""
get_full_output_file_path(output::AbstractOutput) = joinpath(output.run_path, output.filename)

"""$(TYPEDSIGNATURES)
Returns the full path of the output file for a `simulation`. Throws an error if output is not active."""
get_output_path(simulation::AbstractSimulation) = get_output_path(simulation.model)
get_output_path(model::AbstractModel) = get_output_path(model.output)
function get_output_path(output::AbstractOutput)
    output.active || error("Output is not active")
    return joinpath(output.run_path, output.filename)
end

"""$(TYPEDSIGNATURES)
Loads a `var_name` trajectory of the model `M` that has been saved in
a netCDF file during the time stepping."""
function load_trajectory(var_name::Union{Symbol, String}, model::AbstractModel)
    @assert model.output.active "Output is turned off"
    return Array(NCDataset(get_full_output_file_path(model.output))[string(var_name)])
end

"""
$(TYPEDSIGNATURES)
Returns the output time step of the model `M`."""
function get_interval(output::AbstractOutput)
    return output.interval
end

# Fallback for when output is nothing
get_interval(::Nothing) = Millisecond(0)
