# function barrier for all sea ice
@propagate_inbounds sea_ice_timestep!(vars::Variables, model::PrimitiveEquation) =
    timestep!(vars, model.sea_ice, model)

function variables(::AbstractSeaIce)
    return (
        # prescribed sea ice has no step dimension as its not time stepped, dynamic sea ice defines it with one
        PrognosticVariable(:sea_ice_concentration, GridXY(), namespace = :ocean, desc = "Sea ice concentration", units = "1"),
    )
end

function variables(::AbstractDynamicSeaIce, model::AbstractModel)
    nsteps = get_nsteps(model.time_stepping, :ocean)
    pg = nsteps.prognostic
    tg = nsteps.tendency
    return (
        PrognosticVariable(:sea_ice_concentration, OceanXYT(pg), namespace = :ocean, desc = "Sea ice concentration", units = "1"),
        TendencyVariable(:sea_ice_concentration, OceanXYT(tg), namespace = :ocean, desc = "Tendency of sea ice concentration", units = "1/s"),
    )
end

export PrescribedSeaIce

"""Prescribed sea ice that declares the necessary allocations for the sea ice concentration,
but all dynamics are expected to be externally set. Used for coupling to external sea ice models."""
struct PrescribedSeaIce <: AbstractPrescribedSeaIce end
PrescribedSeaIce(::SpectralGrid) = PrescribedSeaIce() # added constructor, just to be consistent with call signatures
initialize!(vars::Variables, ::PrescribedSeaIce, model) = nothing
timestep!(vars::Variables, ::PrescribedSeaIce, model) = nothing

export SeasonalSeaIceClimatology

"""
Seasonal sea ice climatology that reads monthly sea ice concentration fields from file,
interpolates them in time on every time step and writes them to the prognostic variables,
the sea ice counterpart of `SeasonalOceanClimatology`. To be created like

    sea_ice = SeasonalSeaIceClimatology(spectral_grid)

The concentration is prescribed only: freezing and melting do not exchange heat with the ocean,
and the sea surface temperature under the ice is not constrained. With a prescribed sea surface
temperature (e.g. `SeasonalOceanClimatology`) this makes no difference. With a `SlabOcean` the seasonal
latent heat of freezing and melting is not exchanged, and its sea surface temperature can drop
below freezing under the ice. Points without data in the file (land, and ocean without any data
nearby) have no ice. Fields and options are
$(TYPEDFIELDS)"""
@kwdef struct SeasonalSeaIceClimatology{Grid, GridVariable3D} <: AbstractPrescribedSeaIce
    "Grid used for the model"
    grid::Grid

    "[OPTION] Filename of the sea ice concentration"
    file::String = "sea_ice.nc"

    "[OPTION] Path to the sea ice concentration file"
    path::String = joinpath("data", "boundary_conditions", file)

    "[OPTION] Flag to load the file from SpeedyWeatherAssets (true) or locally (false)"
    from_assets::Bool = true

    "[OPTION] SpeedyWeatherAssets version number"
    version::VersionNumber = DEFAULT_ASSETS_VERSION

    "[OPTION] Variable name in netcdf file"
    varname::String = "sic"

    "[OPTION] Grid the sea ice concentration file comes on"
    FieldType::Type{<:AbstractField} = FullGaussianField

    # to be filled from file
    "[DERIVED] Monthly sea ice concentration [1], interpolated onto Grid"
    monthly_concentration::GridVariable3D = zeros(GridVariable3D, grid, 12)
end

# generator function
function SeasonalSeaIceClimatology(SG::SpectralGrid; kwargs...)
    (; GridVariable3D, grid) = SG
    return SeasonalSeaIceClimatology{typeof(grid), GridVariable3D}(; grid, kwargs...)
end

function initialize!(sea_ice::SeasonalSeaIceClimatology, model::PrimitiveEquation)
    (; monthly_concentration) = sea_ice

    concentration = get_asset(
        sea_ice.path;
        from_assets = sea_ice.from_assets,
        name = sea_ice.varname,
        ArrayType = sea_ice.FieldType,
        FileFormat = NCDataset,
        version = sea_ice.version
    )

    # transfer to architecture of model if needed, in the model's precision to interpolate in it,
    # as for the SeasonalOceanClimatology
    NF = eltype(monthly_concentration)
    concentration = on_architecture(
        model.architecture,
        Field(convert.(NF, concentration.data), concentration.grid, concentration.dims)
    )

    @boundscheck fields_match(monthly_concentration, concentration, vertical_only = true) ||
        throw(DimensionMismatch(monthly_concentration, concentration))

    # create interpolator from grid in file to grid used in model, NaNs (no data) are not used
    interp = RingGrids.interpolator(monthly_concentration, concentration, NF = Float32)
    @maybe_jit model.architecture RingGrids.interpolate_ignoring_nan!(monthly_concentration, concentration, interp)

    # no ice where there's no data nearby (NaN), over land, and clamp to [0, 1] as the
    # interpolation can overshoot slightly, broadcast instead of logical indexing (Reactant)
    mc = monthly_concentration.data
    mc .= ifelse.(isnan.(mc), zero(NF), mc)
    mask!(monthly_concentration, model.land_sea_mask, :land; masked_value = 0)
    mc .= max.(min.(mc, one(NF)), zero(NF))

    return nothing
end

# initial conditions for the sea ice are just a "timestep" of the climatology
initialize!(vars::Variables, sea_ice::SeasonalSeaIceClimatology, model) = timestep!(vars, sea_ice, model)

function timestep!(
        vars::Variables,
        sea_ice::SeasonalSeaIceClimatology,
        model::PrimitiveEquation,
    )
    (; monthly_concentration) = sea_ice
    (; sea_ice_concentration) = vars.prognostic.ocean
    NF = eltype(sea_ice_concentration)
    this_month, next_month, weight = monthly_interpolation(vars.prognostic.clock.time, NF)

    launch!(
        architecture(sea_ice_concentration), ArrayWorkOrder, size(sea_ice_concentration),
        interpolate_monthly_climatology_kernel!,
        sea_ice_concentration, monthly_concentration, weight, this_month, next_month
    )

    # the linear interpolation in time can round to just above 1
    ℵ = sea_ice_concentration.data
    ℵ .= max.(min.(ℵ, one(NF)), zero(NF))
    return nothing
end

export ThermodynamicSeaIce

"""Thermodynamic sea ice model using sea ice concentration as
prognostic variable, also modifies sea surface temperature as
cooling below freezing grows sea ice. Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef mutable struct ThermodynamicSeaIce{NF} <: AbstractDynamicSeaIce
    "[OPTION] Freezing temperature of sea water [K]"
    @param freezing_temperature::NF = 273.15 - 1.8 (bounds = Positive,)

    "[OPTION] Melting rate of sea ice [m²/m²/s/K]"
    @param melt_rate::NF = 1.0e-7 (bounds = Nonnegative,)

    "[OPTION] Freezing rate of sea ice [m²/m²/K]"
    @param freeze_rate::NF = 0.5 (bounds = Nonnegative,)
end

ThermodynamicSeaIce(SG::SpectralGrid; kwargs...) = ThermodynamicSeaIce{SG.NF}(; kwargs...)
initialize!(::ThermodynamicSeaIce, ::AbstractModel) = nothing
initialize!(vars::Variables, sea_ice_model::ThermodynamicSeaIce, model::PrimitiveEquation) = nothing

function timestep!(vars::Variables, sea_ice_model::ThermodynamicSeaIce, model::PrimitiveEquation)
    # escape immediately if there is no sea surface temperature
    haskey(vars.prognostic.ocean, :sea_surface_temperature) || return nothing

    # if ocean does not have an SST tendency use scratch array to write into the void
    dsst = haskey(vars.tendencies.ocean, :sea_surface_temperature) ?
        get_tendency_step(vars.tendencies.ocean.sea_surface_temperature, time_stepper(model.time_stepping, :ocean), model.ocean) :
        vars.scratch.grid.a_2D

    # sea ice concentration written as \aleph yay!
    dℵ = get_tendency_step(vars.tendencies.ocean.sea_ice_concentration, time_stepper(model.time_stepping, :ocean), sea_ice_model)
    sst = get_prognostic_step(vars.prognostic.ocean.sea_surface_temperature, time_stepper(model.time_stepping, :ocean), model.ocean)
    
    @boundscheck size(dsst) == size(dℵ) == size(sst) || throw(BoundsError())

    Δt = time_step(model.time_stepping, :ocean, vars.prognostic.clock)
    (; land_fraction) = model.land_sea_mask

    m = sea_ice_model.melt_rate             # melt rate [m²/m²/s/K]
    f = sea_ice_model.freeze_rate           # freeze rate [m²/m²/K]
    T_freeze = sea_ice_model.freezing_temperature
    parameters = (; m, f, T_freeze, Δt)

    launch!(
        architecture(dℵ), LinearWorkOrder, size(dℵ), sea_ice_kernel!,
        dℵ, dsst, sst, land_fraction, parameters
    )
    return nothing
end

@kernel inbounds = true function sea_ice_kernel!(dℵ, dsst, sst, land_fraction, parameters)
    ij = @index(Global, Linear)     # every grid point ij

    if land_fraction[ij] < 1        # at least partially ocean
        (; m, f, T_freeze, Δt) = parameters

        # melt as a relaxation term wrt to freezing, freezing below is an adjustment in filter!
        dT = sst[ij] - T_freeze                     # difference to freezing temperature
        dℵ[ij] = -m * max(dT, 0)                    # sea ice tendency, melt if above freezing
    end
end

# applied after the time stepping for any kind of "hacky" correction
function Base.filter!(vars::Variables, sea_ice_model::ThermodynamicSeaIce, model::PrimitiveEquation)
    ℵ = vars.prognostic.ocean.sea_ice_concentration

    # freezing is an adjustment after the time step (not a tendency) so that it is independent
    # of the ocean time stepper: freeze sea ice below freezing and restore SST to freezing
    if haskey(vars.prognostic.ocean, :sea_surface_temperature)
        sst = vars.prognostic.ocean.sea_surface_temperature
        (; freeze_rate, freezing_temperature) = sea_ice_model
        ocean = model.land_sea_mask.land_fraction.data .< 1     # at least partially ocean

        ℵ.data .+= ocean .* freeze_rate .* max.(freezing_temperature .- sst.data, zero(freezing_temperature))

        # only change SST if not prescribed (i.e. the ocean has an SST tendency)
        if haskey(vars.tendencies.ocean, :sea_surface_temperature)
            sst.data .= ifelse.(ocean, max.(sst.data, freezing_temperature), sst.data)
        end
    end

    # clamp sea ice concentration in [0, 1], bounds of the same type as Reactant warns for mixed types
    NF = eltype(ℵ)
    ℵ .= max.(min.(ℵ, one(NF)), zero(NF))
    return nothing
end
