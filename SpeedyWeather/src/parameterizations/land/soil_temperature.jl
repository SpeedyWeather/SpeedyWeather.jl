abstract type AbstractLandTemperature <: AbstractLandComponent end
abstract type AbstractDynamicLandTemperature <: AbstractLandTemperature end
abstract type AbstractPrescribedLandTemperature <: AbstractLandTemperature end

function variables(::AbstractPrescribedLandTemperature)
    return (
        PrognosticVariable(:soil_temperature, LandXYZ(), namespace = :land, desc = "Soil temperature", units = "K"),
    )
end

export SeasonalLandTemperature

"""SeasonalLandTemperature model that prescribes land surface temperature from a monthly climatology file.
The temperature is linearly interpolated between months based on the model time.
$(TYPEDFIELDS)"""
@kwdef struct SeasonalLandTemperature{NF, GridVariable3D} <: AbstractPrescribedLandTemperature
    "[OPTION] filename of land surface temperatures"
    file::String = "land_surface_temperature.nc"

    "[OPTION] path to the folder containing the lst"
    path::String = joinpath("data", "boundary_conditions", file)

    "[OPTION] flag to check for lst in SpeedyWeatherAssets or locally"
    from_assets::Bool = true

    "[OPTION] SpeedyWeatherAssets version number"
    version::VersionNumber = DEFAULT_ASSETS_VERSION

    "[OPTION] variable name in netcdf file"
    varname::String = "lst"

    "[OPTION] Grid the land surface temperature file comes on"
    FieldType::Type{<:AbstractField} = FullGaussianField

    "[OPTION] Apply land-sea mask to use fallback ocean temperature for ocean-only points?"
    mask::Bool = true

    "[OPTION] Fallback ocean temperature when mask=true [K]"
    ocean_temperature::NF = 285

    # to be filled from file
    "Monthly land surface temperatures [K], interpolated onto Grid"
    monthly_temperature::GridVariable3D
end

# TODO to adapt create a ManualSeasonalLandTemperature component like AlbedoClimatology is adapted to ManualAlbedo
# Adapt.adapt_structure(to, temp::SeasonalLandTemperature) = adapt(to, ManualSeasonalLandTemperature(temp.monthly_temperature))

# generator function
function SeasonalLandTemperature(SG::SpectralGrid, geometry::LandGeometryOrNothing = nothing; kwargs...)
    (; NF, GridVariable3D, grid) = SG
    monthly_temperature = zeros(GridVariable3D, grid, 12)  # 12 months
    return SeasonalLandTemperature{NF, GridVariable3D}(; monthly_temperature, kwargs...)
end

function initialize!(land::SeasonalLandTemperature, model::PrimitiveEquation)
    (; monthly_temperature) = land

    # LOAD NETCDF FILE
    lst = get_asset(
        land.path;
        from_assets = land.from_assets,
        name = land.varname,
        ArrayType = land.FieldType,
        FileFormat = NCDataset,
        version = land.version
    )

    # in the model's precision to interpolate in it, not in that of the file (Float32), see EarthOrography
    NF = eltype(monthly_temperature)
    lst = on_architecture(model.architecture, Field(convert.(NF, lst.data), lst.grid, lst.dims))

    @boundscheck fields_match(monthly_temperature, lst, vertical_only = true) ||
        throw(DimensionMismatch(monthly_temperature, lst))

    # create interpolator from grid in file to grid used in model
    interp = RingGrids.interpolator(monthly_temperature, lst, NF = Float32)
    @maybe_jit model.architecture RingGrids.interpolate_ignoring_nan!(monthly_temperature, lst, interp)

    # mask ocean points to fallback ocean temperature
    # set ocean "land" temperature points (100% ocean only)
    masked_value = land.ocean_temperature
    if land.mask
        # Replace NaN values in soil temperature with a fallback ocean temperature
        # unpack via .data due to broadcasting issues, broadcast instead of logical indexing,
        # which falls back to scalar indexing on Reactant
        mtd = monthly_temperature.data
        mtd .= ifelse.(isnan.(mtd), masked_value, mtd)

        # but land-sea mask may not align so also set those 100% ocean points to
        # the same fallback ocean temperature
        mask!(monthly_temperature, model.land_sea_mask, :ocean; masked_value)
    end
    return nothing
end

function initialize!(
        vars::Variables,
        land::SeasonalLandTemperature,
        model::PrimitiveEquation,
    )
    # initialize land temperature by "running" the step at the current time
    return timestep!(vars, land, model)
end

function timestep!(
        vars::Variables,
        land::SeasonalLandTemperature,
        model,
    )
    (; monthly_temperature) = land
    (; soil_temperature) = vars.prognostic.land
    this_month, next_month, weight = monthly_interpolation(vars.prognostic.clock.time, eltype(soil_temperature))

    launch!(
        architecture(soil_temperature), RingGridWorkOrder, size(soil_temperature),
        interpolate_monthly_climatology_kernel!,
        soil_temperature, monthly_temperature, weight, this_month, next_month
    )

    return nothing
end

# CONSTANT LAND CLIMATOLOGY
export ConstantLandTemperature
@parameterized @kwdef struct ConstantLandTemperature{NF} <: AbstractPrescribedLandTemperature
    "[OPTION] Globally constant temperature"
    @param temperature::NF = 285 (bounds = Positive,)

    "[OPTION] Apply land-sea mask to use fallback ocean temperature for ocean-only points?"
    mask::Bool = true

    "[OPTION] Fallback ocean temperature when mask=true [K]"
    ocean_temperature::NF = 285
end

# generator function
ConstantLandTemperature(SG::SpectralGrid, geometry::LandGeometryOrNothing = nothing; kwargs...) = ConstantLandTemperature{SG.NF}(; kwargs...)

initialize!(land::ConstantLandTemperature, model::PrimitiveEquation) = nothing
function initialize!(
        vars::Variables,
        land::ConstantLandTemperature,
        model::PrimitiveEquation,
    )
    set!(vars.prognostic.land.soil_temperature, land.temperature)
    land.mask && mask!(vars.prognostic.land.soil_temperature, model.land_sea_mask, :ocean; masked_value = land.ocean_temperature)
    return nothing
end

# temperature is constant so do nothing during land timestep
timestep!(vars::Variables, land::ConstantLandTemperature, args...) = nothing

export LandBucketTemperature

"""MITgcm's two-layer soil model (https://mitgcm.readthedocs.io/en/latest/phys_pkgs/land.html).
Fields are $(TYPEDFIELDS)"""
@kwdef struct LandBucketTemperature{NF} <: AbstractDynamicLandTemperature
    "[OPTION] Apply land-sea mask to set ocean-only points?"
    mask::Bool = true

    "[OPTION] Initial soil temperature over ocean [K]"
    ocean_temperature::NF = 285
end

Adapt.@adapt_structure LandBucketTemperature

# generator function
LandBucketTemperature(SG::SpectralGrid, geometry::LandGeometryOrNothing = nothing; kwargs...) = LandBucketTemperature{SG.NF}(; kwargs...)

function variables(::LandBucketTemperature, model::AbstractModel)
    nsteps = get_nsteps(model.time_stepping, :land)
    pg = nsteps.prognostic
    tg = nsteps.tendency
    return (
        PrognosticVariable(:soil_temperature, LandXYZT(pg), desc = "Soil temperature", units = "K", namespace = :land),
        TendencyVariable(:soil_temperature, LandXYZT(tg), desc = "Tendency of soil temperature", units = "K/s", namespace = :land),
        
        ParameterizationVariable(:surface_shortwave_down, Grid2D(), desc = "Surface shortwave radiation down", units = "W/m²"),
        ParameterizationVariable(:surface_shortwave_up, Grid2D(), desc = "Surface shortwave radiation up", units = "W/m²", namespace = :land),
        ParameterizationVariable(:surface_longwave_down, Grid2D(), desc = "Surface longwave radiation down", units = "W/m²"),
        ParameterizationVariable(:surface_longwave_up, Grid2D(), desc = "Surface longwave radiation up", units = "W/m²", namespace = :land),
        ParameterizationVariable(:sensible_heat_flux, Grid2D(), desc = "Sensible heat flux", units = "W/m²", namespace = :land),
    )
end

function initialize!(land::LandBucketTemperature, model::PrimitiveEquation)
    nlayers = get_nlayers(model.land)
    @assert nlayers == 2 "LandBucketTemperature only works with 2 soil layers " *
        "but geometry.nlayers = $nlayers given. Ignoring additional layers."
    return nothing
end

function initialize!(
        vars::Variables,
        land::LandBucketTemperature,
        model,
    )
    # create a seasonal model, initialize it and the variables
    seasonal_model = SeasonalLandTemperature(model.spectral_grid, model.land.geometry)
    initialize!(seasonal_model, model)
    initialize!(vars, seasonal_model, model)
    # (seasonal model will be garbage collected hereafter)

    # set ocean "land" temperature points (100% ocean only)
    if land.mask
        masked_value = land.ocean_temperature
        # TODO currently requries .data because of broadcasting issues
        # broadcast instead of logical indexing, which falls back to scalar indexing on Reactant
        lst = vars.prognostic.land.soil_temperature.data
        lst .= ifelse.(isnan.(lst), masked_value, lst)
        mask!(vars.prognostic.land.soil_temperature, model.land_sea_mask, :ocean; masked_value)
    end
    return nothing
end

function timestep!(
        vars::Variables,
        land::LandBucketTemperature,
        model::PrimitiveEquation,
    )
    soil_temperature = get_prognostic_step(vars.prognostic.land.soil_temperature, time_stepper(model.time_stepping, :land), land)
    soil_temperature_tendency = get_tendency_step(vars.tendencies.land.soil_temperature, time_stepper(model.time_stepping, :land), land)
    soil_moisture = haskey(vars.prognostic.land, :soil_moisture) ? 
        get_prognostic_step(vars.prognostic.land.soil_moisture, time_stepper(model.time_stepping, :land), land) : nothing

    Lᵥ = latent_heat_condensation(model.atmosphere)
    Lᵢ = latent_heat_fusion(model.atmosphere)

    (; land_fraction) = model.land_sea_mask
    (; thermodynamics, geometry) = model.land

    # Sum up flux F following Frierson et al. 2006, eq (1)
    # use separate land fluxes (not ocean)
    Rsd = vars.parameterizations.surface_shortwave_down         # before albedo reflection
    Rsu = vars.parameterizations.land.surface_shortwave_up      # only albedo reflection
    Rld = vars.parameterizations.surface_longwave_down          # all in [W/m²]
    Rlu = vars.parameterizations.land.surface_longwave_up
    S = vars.parameterizations.land.sensible_heat_flux

    # except these in [kg/s/m²]
    H = haskey(vars.parameterizations.land, :surface_humidity_flux) ? vars.parameterizations.land.surface_humidity_flux : nothing
    M = haskey(vars.parameterizations.land, :snow_melt_rate) ? vars.parameterizations.land.snow_melt_rate : nothing

    @boundscheck fields_match(soil_temperature, Rsd, Rsu, Rld, Rlu, S, horizontal_only = true) ||
        throw(DimensionMismatch(soil_temperature, Rsd))
    @boundscheck size(soil_temperature, 2) == 2 || throw(DimensionMismatch)

    λ = thermodynamics.heat_conductivity_dry_soil
    γ = thermodynamics.field_capacity
    Cw = thermodynamics.heat_capacity_water
    Cs = thermodynamics.heat_capacity_dry_soil
    z₁ = geometry.layer_thickness[1]
    z₂ = geometry.layer_thickness[2]
    Δ = 2λ / (z₁ + z₂)   # thermal diffusion operator [W/(m² K)]

    params = (; Lᵥ, Lᵢ, γ, Cw, Cs, z₁, z₂, Δ)

    launch!(
        architecture(soil_temperature), LinearWorkOrder, (size(soil_temperature, 1),), land_bucket_temperature_kernel!,
        soil_temperature_tendency, soil_temperature, land_fraction, soil_moisture, Rsd, Rsu, Rlu, Rld, S, H, M,
        params
    )

    return nothing
end

@kernel inbounds = true function land_bucket_temperature_kernel!(
        soil_temperature_tendency, soil_temperature, land_fraction, soil_moisture, Rsd, Rsu, Rlu, Rld, S, H, M, params
    )

    ij = @index(Global, Linear)

    if land_fraction[ij] > 0               # at least partially land
        (; Lᵥ, Lᵢ, γ, Cw, Cs, z₁, z₂, Δ) = params

        # Cooling from snow melt rate, in [W/m²] = [J/kg] * [kg/m²/s]
        Q_melt = isnothing(M) ? zero(Lᵢ) : Lᵢ * M[ij]

        # latent heat flux [W/m²], zero if H not available
        L = isnothing(H) ? zero(Lᵥ) : Lᵥ * H[ij]

        # total surface downward heat flux [W/m^2]
        F = Rsd[ij] - Rsu[ij] - Rlu[ij] + Rld[ij] - L - S[ij] - Q_melt

        # heat capacity of the (wet) soil layers 1 and 2 [J/(m³ K)]
        # ignore snow here
        C₁ = isnothing(soil_moisture) ? Cs : Cw * soil_moisture[ij, 1] * γ + Cs
        C₂ = isnothing(soil_moisture) ? Cs : Cw * soil_moisture[ij, 2] * γ + Cs

        # vertical diffusion term between layers
        D = Δ * (soil_temperature[ij, 1] - soil_temperature[ij, 2])

        # Equation in 8.5.2.2 of the MITgcm users guide (Land package)
        soil_temperature_tendency[ij, 1] = (F - D) / (z₁ * C₁)
        soil_temperature_tendency[ij, 2] = D / (z₂ * C₂)
    end
end
