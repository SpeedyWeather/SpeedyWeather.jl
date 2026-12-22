# variable that AbstractOcean requires, dynamic oceans should define it with a time dimension
function variables(::AbstractOcean)
    return (
        PrognosticVariable(:sea_surface_temperature, GridXY(), namespace = :ocean, units = "K", desc = "Sea surface temperature"),
    )
end

# function barrier for all oceans
ocean_timestep!(vars::Variables, model::PrimitiveEquation) = timestep!(vars, model.ocean, model)
initialize!(vars::Variables, ocean::AbstractOcean, model) =
    @warn "`$(typeof(ocean))` does not have an `initialize!(::Variables, ::$(typeof(ocean)), model)` method " *
    "to set the initial conditions for the ocean prognostic variables."

export PrescribedOcean

"""
Prescribed ocean that declares the necessary allocations for the sea surface temperature,
but all dynamics are expected to be externally set. Used for coupling to external ocean models.
"""
struct PrescribedOcean <: AbstractPrescribedOcean end
PrescribedOcean(::SpectralGrid) = PrescribedOcean() # added constructor, just to be consistent with call signatures
initialize!(vars::Variables, ::PrescribedOcean, model) = nothing
timestep!(vars::Variables, ::PrescribedOcean, model) = nothing

export SeasonalOceanClimatology

"""
Seasonal ocean climatology that reads monthly sea surface temperature
fields from file, and interpolates them in time on every time step
and writes them to the prognostic variables.
Fields and options are
$(TYPEDFIELDS)"""
@kwdef struct SeasonalOceanClimatology{NF, Grid, GridVariable3D} <: AbstractPrescribedOcean
    "Grid used for the model"
    grid::Grid

    "[OPTION] Filename of sea surface temperatures"
    file::String = "sea_surface_temperature.nc"

    "[OPTION] path to the folder containing the sst"
    path::String = joinpath("data", "boundary_conditions", file)

    "[OPTION] flag to check for sst in SpeedyWeatherAssets or locally"
    from_assets::Bool = true

    "[OPTION] SpeedyWeatherAssets version number"
    version::VersionNumber = DEFAULT_ASSETS_VERSION

    "[OPTION] Variable name in netcdf file"
    varname::String = "sst"

    "[OPTION] Grid the sea surface temperature file comes on"
    FieldType::Type{<:AbstractField} = FullGaussianField

    "[OPTION] Mask initial sea surface temperature with land-sea mask?"
    mask::Bool = true

    "[OPTION] SST over land [K]"
    land_temperature::NF = 285

    # to be filled from file
    "[DERIVED] Monthly sea surface temperatures [K], interpolated onto Grid"
    monthly_temperature::GridVariable3D = zeros(GridVariable3D, grid, 12)
end

# generator function
function SeasonalOceanClimatology(SG::SpectralGrid; kwargs...)
    (; NF, GridVariable3D, grid) = SG
    return SeasonalOceanClimatology{NF, typeof(grid), GridVariable3D}(; grid, kwargs...)
end

function initialize!(ocean::SeasonalOceanClimatology, model::PrimitiveEquation)
    (; monthly_temperature) = ocean

    sst = get_asset(
        ocean.path;
        from_assets = ocean.from_assets,
        name = ocean.varname,
        ArrayType = ocean.FieldType,
        FileFormat = NCDataset,
        version = ocean.version
    )

    # transfer to architecture of model if needed, in the model's precision to interpolate in it, not in
    # that of the file (Float32), see EarthOrography
    NF = eltype(monthly_temperature)
    sst = on_architecture(model.architecture, Field(convert.(NF, sst.data), sst.grid, sst.dims))

    @boundscheck fields_match(monthly_temperature, sst, vertical_only = true) ||
        throw(DimensionMismatch(monthly_temperature, sst))

    # create interpolator from grid in file to grid used in model
    interp = RingGrids.interpolator(monthly_temperature, sst, NF = Float32)
    @maybe_jit model.architecture RingGrids.interpolate_ignoring_nan!(monthly_temperature, sst, interp)

    if ocean.mask
        # broadcast instead of logical indexing, which falls back to scalar indexing on Reactant
        mt = monthly_temperature.data
        mt .= ifelse.(isnan.(mt), ocean.land_temperature, mt)
        mask!(monthly_temperature, model.land_sea_mask, :land; masked_value = ocean.land_temperature)
    end

    return nothing
end

# initial conditions for the ocean are just a "timestep" of the climatology
initialize!(vars::Variables, ocean::SeasonalOceanClimatology, model) = timestep!(vars, ocean, model)

function timestep!(
        vars::Variables,
        ocean::SeasonalOceanClimatology,
        model::PrimitiveEquation,
    )
    (; monthly_temperature) = ocean
    (; sea_surface_temperature) = vars.prognostic.ocean
    this_month, next_month, weight = monthly_interpolation(vars.prognostic.clock.time, eltype(sea_surface_temperature))

    launch!(
        architecture(sea_surface_temperature), ArrayWorkOrder, size(sea_surface_temperature),
        interpolate_monthly_climatology_kernel!,
        sea_surface_temperature, monthly_temperature, weight, this_month, next_month
    )

    return nothing
end

"""$(TYPEDSIGNATURES)
Months and weight to interpolate a monthly climatology linearly in time at `time`,
`(1 - weight) * monthly[this_month] + weight * monthly[next_month]` with the weight the
fraction of the month's days passed (full days only). Returns `(this_month, next_month, weight)`,
the weight of type `NF`, pass the variable's eltype as it's a kernel argument (Metal doesn't support
`Float64`). Branch-free, so that it also works for the traced clock on Reactant
(`Dates.daysinmonth` is overloaded for traced numbers in the Reactant extension)."""
function monthly_interpolation(time, ::Type{NF} = Float64) where {NF}
    year, this_month, day = Dates.yearmonthday(time)
    next_month = (this_month % 12) + 1      # mod for dec 12 -> jan 1

    # linear interpolation weight between the two months, in NF via promotion as Reactant's traced
    # numbers can't be `convert`ed
    # TODO check whether this shifts the climatology by 1/2 a month
    weight = (day - 1) * one(NF) / (Dates.daysinmonth(year, this_month) * one(NF))
    return this_month, next_month, weight
end

@kernel inbounds = true function interpolate_monthly_climatology_kernel!(
        var, monthly, weight, this_month, next_month
    )
    I = @index(Global, Cartesian)                       # always launch over size(var)
    ijk = ndims(monthly) == 2 ? (I[1],) : (I[1], I[2])  # if monthly is 2D, ignore vertical index

    # convert explicitly, with Reactant the scalar arguments are traced numbers that can't index
    # or be converted implicitly
    this_month = convert(Int, this_month)
    next_month = convert(Int, next_month)
    w = convert(eltype(var), weight)
    var[I] = (1 - w) * monthly[ijk..., this_month] + w * monthly[ijk..., next_month]
end

# CONSTANT OCEAN CLIMATOLOGY
export ConstantOceanClimatology

"""
Constant ocean climatology that reads monthly sea surface temperature
fields from file, and interpolates them only for the initial conditions
in time to be stored in the prognostic variables. It is therefore an
ocean from climatology but without a seasonal cycle that is constant in time.
To be created like

    ocean = SeasonalOceanClimatology(spectral_grid)

and the ocean time is set with `initialize!(model, time=time)`.
Fields and options are
$(TYPEDFIELDS)"""
@kwdef struct ConstantOceanClimatology{NF} <: AbstractPrescribedOcean
    "[OPTION] filename of sea surface temperatures"
    file::String = "sea_surface_temperature.nc"

    "[OPTION] path to the folder containing the sst"
    path::String = joinpath("data", "boundary_conditions", file)

    "[OPTION] flag to check for sst in SpeedyWeatherAssets or locally"
    from_assets::Bool = true

    "[OPTION] SpeedyWeatherAssets version number"
    version::VersionNumber = DEFAULT_ASSETS_VERSION

    "[OPTION] Variable name in netcdf file"
    varname::String = "sst"

    "[OPTION] Grid the sea surface temperature file comes on"
    FieldType::Type{<:AbstractField} = FullGaussianField

    "[OPTION] Mask initial sea surface temperature with land-sea mask?"
    mask::Bool = true

    "[OPTION] SST over land [K]"
    land_temperature::NF = 285
end

# generator
ConstantOceanClimatology(SG::SpectralGrid; kwargs...) = ConstantOceanClimatology{SG.NF}(; kwargs...)

# nothing to initialize for model.ocean
initialize!(::ConstantOceanClimatology, ::PrimitiveEquation) = nothing

# initial conditions for the ocean are just a "timestep" of the climatology
function initialize!(vars::Variables, ocean_model::ConstantOceanClimatology, model)

    # create a seasonal model, initialize it and the variables
    (; path, file, varname, FieldType, mask, land_temperature) = ocean_model
    (; NF, GridVariable3D, grid) = model.spectral_grid
    seasonal_model = SeasonalOceanClimatology{NF, typeof(grid), GridVariable3D}(;
        grid, path, file, varname, FieldType, mask, land_temperature
    )
    initialize!(seasonal_model, model)

    # now set the initial conditions for the ocean prognostic variables with the seasonal model
    # (seasonal model will be garbage collected hereafter)
    initialize!(vars, seasonal_model, model)

    return nothing
end

# constant climatology does not change in time, so timestep! is a no-op
timestep!(vars::Variables, ocean_model::ConstantOceanClimatology, model) = nothing

# AQUAPLANET
export AquaPlanet

"""
AquaPlanet sea surface temperatures that are constant in time and longitude,
but vary in latitude following a coslat². To be created like

    ocean = AquaPlanet(spectral_grid, temperature_equator=302, temperature_poles=273)

Fields and options are
$(TYPEDFIELDS)"""
@parameterized @kwdef struct AquaPlanet{NF} <: AbstractPrescribedOcean
    "[OPTION] Temperature on the Equator [K]"
    @param temperature_equator::NF = 302 (bounds = Positive,)

    "[OPTION] Temperature at the poles [K]"
    @param temperature_poles::NF = 273 (bounds = Positive,)

    "[OPTION] Mask initial sea surface temperature with land-sea mask?"
    mask::Bool = true

    "[OPTION] SST over land [K]"
    land_temperature::NF = 285
end

# generator function
AquaPlanet(SG::SpectralGrid; kwargs...) = AquaPlanet{SG.NF}(; kwargs...)

# nothing to initialize for AquaPlanet model itself
initialize!(::AquaPlanet, ::PrimitiveEquation) = nothing

# set initial conditions: cos²(lat) SST profile
function initialize!(vars::Variables, ocean_model::AquaPlanet, model::PrimitiveEquation)
    sea_surface_temperature = get_step(vars.prognostic.ocean.sea_surface_temperature, 1)
    Te, Tp = ocean_model.temperature_equator, ocean_model.temperature_poles
    sst(λ, φ) = (Te - Tp) * cos(deg2rad(φ))^2 + Tp
    set!(sea_surface_temperature, sst, model.geometry)

    if ocean_model.mask
        masked_value = ocean_model.land_temperature
        mask!(vars.prognostic.ocean.sea_surface_temperature, model.land_sea_mask, :land; masked_value)
    end

    return nothing
end

# SST is constant in time, so timestep! is a no-op
timestep!(vars::Variables, ocean_model::AquaPlanet, model::PrimitiveEquation) = nothing

export SlabOcean

"""Interactive slab ocean model that evolves sea surface temperature with the central time stepper.
Tendencies are from net surface radiation and surface latent and sensible heat fluxes.
The effective mixed-layer heat capacity is `specific_heat_capacity * mixed_layer_depth * density`.
Initialised from seasonal SST climatology, with land points set to `land_temperature`.
Heat is transported horizontally within the mixed layer by the `heat_transport` component. The default
`SlabOcean(spectral_grid)` uses an [`OceanHeatDiffusion`](@ref) tuned for Earth, with a higher diffusivity in the northern
(6e6 m³/s) than in the southern hemisphere (1.75e6 m³/s). For an aquaplanet or other continents set a uniform one,
`heat_transport = OceanHeatDiffusion(spectral_grid)`, or none, `heat_transport = NoOceanHeatTransport()`.
Fields are $(TYPEDFIELDS)"""
@parameterized @kwdef mutable struct SlabOcean{NF, HeatTransport <: AbstractOceanHeatTransport} <: AbstractDynamicOcean
    "[OPTION] Specific heat capacity of water [J/kg/K]"
    specific_heat_capacity::NF = 4184

    "[OPTION] Average mixed-layer depth [m]"
    @param mixed_layer_depth::NF = 50 (bounds = Positive,)

    "[OPTION] Density of water [kg/m³]"
    density::NF = 1000

    "[OPTION] Mask initial sea surface temperature with land-sea mask?"
    mask::Bool = true

    "[OPTION] SST over land [K]"
    land_temperature::NF = 285

    "[OPTION] Horizontal heat transport in the mixed layer"
    @component heat_transport::HeatTransport = NoOceanHeatTransport()

    "[DERIVED] Effective mixed-layer heat capacity [J/K/m²]"
    heat_capacity_mixed_layer::NF = specific_heat_capacity * mixed_layer_depth * density
end

# generator function, with ocean heat transport by default
SlabOcean(SG::SpectralGrid; heat_transport = earth_heat_diffusion(SG), kwargs...) =
    SlabOcean{SG.NF, typeof(heat_transport)}(; heat_transport, kwargs...)

# diffusivities [m³/s] tuned with the sea ice at T32L8: a sea ice area close to the observed with ThermodynamicSeaIce, and
# the same climate as with the SeasonalSeaIceClimatology
earth_heat_diffusion(SG::SpectralGrid) = OceanHeatDiffusion(SG; diffusivity_depth = 6.0e6, southern_ratio = 1.75 / 6)

function variables(ocean_model::SlabOcean, model::AbstractModel)
    nsteps = get_nsteps(model.time_stepping, :ocean)
    pg = nsteps.prognostic
    tg = nsteps.tendency
    return (
        PrognosticVariable(:sea_surface_temperature, OceanXYT(pg), namespace = :ocean, desc = "Sea surface temperature", units = "K"),
        TendencyVariable(:sea_surface_temperature, OceanXYT(tg), namespace = :ocean, desc = "Tendency of sea surface temperature", units = "K/s"),

        ParameterizationVariable(:surface_shortwave_down, Grid2D(), desc = "Surface shortwave radiation down", units = "W/m^2"),
        ParameterizationVariable(:surface_shortwave_up, Grid2D(), desc = "Surface shortwave radiation up over ocean", units = "W/m^2", namespace = :ocean),
        ParameterizationVariable(:surface_longwave_down, Grid2D(), desc = "Surface longwave radiation down", units = "W/m^2"),
        ParameterizationVariable(:surface_longwave_up, Grid2D(), desc = "Surface longwave radiation up over ocean", units = "W/m^2", namespace = :ocean),

        ParameterizationVariable(:surface_humidity_flux, Grid2D(), desc = "Surface humidity flux", units = "kg/s/m^2", namespace = :ocean),
        ParameterizationVariable(:surface_sensible_heat_flux, Grid2D(), desc = "Surface sensible heat flux", units = "kg/s/m^2", namespace = :ocean),
        variables(ocean_model.heat_transport, model)...,
    )
end

# the heat transport stencil depends on the land-sea mask and the time step, rebuild it when they change
# with set!, but only if already initialized (otherwise initialize! builds it)
land_sea_mask_or_time_step_changed!(ocean_model::AbstractOcean, model::AbstractModel) = nothing
land_sea_mask_or_time_step_changed!(ocean_model::SlabOcean, model::AbstractModel) =
    heat_transport_changed!(ocean_model.heat_transport, ocean_model, model)

# only the heat transport has to be initialized for the SlabOcean itself
initialize!(ocean_model::SlabOcean, model::PrimitiveEquation) = initialize!(ocean_model.heat_transport, ocean_model, model)

# set initial conditions from seasonal climatology, then fill land points
function initialize!(vars::Variables, ocean_model::SlabOcean, model::PrimitiveEquation)
    # create a seasonal model, initialize it and the variables
    seasonal_model = SeasonalOceanClimatology(model.spectral_grid)
    initialize!(seasonal_model, model)
    initialize!(vars, seasonal_model, model)
    # (seasonal model will be garbage collected hereafter)

    # set land "sst" points (100% land only)
    if ocean_model.mask
        masked_value = ocean_model.land_temperature
        # broadcast instead of logical indexing, which falls back to scalar indexing on Reactant
        sst = vars.prognostic.ocean.sea_surface_temperature.data
        sst .= ifelse.(isnan.(sst), masked_value, sst)

        # cap initial conditions at sea ice freezing temperature
        if hasproperty(model, :sea_ice) && hasproperty(model.sea_ice, :freezing_temperature)
            Tf = model.sea_ice.freezing_temperature
            sst .= max.(sst, Tf)
        end

        mask!(vars.prognostic.ocean.sea_surface_temperature, model.land_sea_mask, :land; masked_value)
    end

    return nothing
end

function timestep!(vars::Variables, ocean_model::SlabOcean, model::PrimitiveEquation)
    dsst = get_tendency_step(vars.tendencies.ocean.sea_surface_temperature, time_stepper(model.time_stepping, :ocean), ocean_model)

    Lᵥ = latent_heat_condensation(model.atmosphere)
    C₀⁻¹ = inv(ocean_model.heat_capacity_mixed_layer)
    (; land_fraction) = model.land_sea_mask
    params = (; C₀⁻¹, Lᵥ)                                       # pack into NamedTuple for kernel

    # Frierson et al. 2006, eq (1), all W/m² except humidity flux in kg/m²/s
    Rsd = vars.parameterizations.surface_shortwave_down         # before albedo
    Rsu = vars.parameterizations.ocean.surface_shortwave_up     # reflected from albedo
    Rld = vars.parameterizations.surface_longwave_down
    Rlu = vars.parameterizations.ocean.surface_longwave_up
    S = vars.parameterizations.ocean.sensible_heat_flux
    H = vars.parameterizations.ocean.surface_humidity_flux      # [kg/m²/s]

    # the part of the surface energy budget that melts sea ice at its top instead (ThermodynamicSeaIce)
    M = haskey(vars.parameterizations.ocean, :sea_ice_top_melt) ? vars.parameterizations.ocean.sea_ice_top_melt : nothing

    @boundscheck size(dsst) == size(Rsd) == size(Rsu) == size(Rld) == size(Rlu) || throw(BoundsError())
    @boundscheck size(dsst) == size(S) == size(H) || throw(BoundsError())

    launch!(
        architecture(dsst), LinearWorkOrder, size(dsst), slab_ocean_kernel!,
        dsst, land_fraction, Rsd, Rsu, Rld, Rlu, H, S, M, params
    )
    heat_transport!(dsst, vars, ocean_model.heat_transport, ocean_model, model)     # no-op for NoOceanHeatTransport
    return nothing
end

@kernel inbounds = true function slab_ocean_kernel!(dsst, land_fraction, Rsd, Rsu, Rld, Rlu, H, S, M, params)
    ij = @index(Global, Linear)         # every grid point ij
    if land_fraction[ij] < 1            # at least partially ocean
        (; C₀⁻¹, Lᵥ) = params
        dsst[ij] = C₀⁻¹ * (Rsd[ij] - Rsu[ij] - Rlu[ij] + Rld[ij] - Lᵥ * H[ij] - S[ij] - sea_ice_top_melt(M, ij))
    end
end

# heat flux [W/m²] that melts sea ice at its top, zero without a sea ice model that computes it
@inline sea_ice_top_melt(M, ij) = M[ij]
@inline sea_ice_top_melt(::Nothing, ij) = false     # strong zero: x - false == x bitwise
