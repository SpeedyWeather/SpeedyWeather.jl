abstract type AbstractOrography <: AbstractModelComponent end

# adapt to GPU only the fields themselves
Adapt.adapt_structure(to, orog::AbstractOrography) = (orography = adapt_structure(to, orog.orography),)

# general constructor with empty arrays (will be initialized in initialize!)
function (O::Type{<:AbstractOrography})(spectral_grid::SpectralGrid; kwargs...)
    (; GridVariable2D, grid) = spectral_grid
    orography = zeros(GridVariable2D, grid)
    return O(; orography, kwargs...)
end

# default smoothing parameters, used by set! for orographies that don't define their own
# smoothing on by default: unsmoothed orography makes the (spectral) surface pressure ring
const DEFAULT_OROGRAPHY_SMOOTHING = (
    smoothing = true,
    smoothing_power = 1.0,
    smoothing_strength = 0.1,
    smoothing_fraction = 0.05,
)

"""$(TYPEDSIGNATURES)
Smoothing parameters of orography `orog` as NamedTuple with fields `smoothing`, `smoothing_power`,
`smoothing_strength`, `smoothing_fraction`. Returns the fields of `orog` if it has them,
otherwise the defaults (smoothing on)."""
smoothing_parameters(orog::AbstractOrography) = NamedTuple{keys(DEFAULT_OROGRAPHY_SMOOTHING)}(
    hasfield(typeof(orog), k) ? getfield(orog, k) : v for (k, v) in pairs(DEFAULT_OROGRAPHY_SMOOTHING)
)

"""$(TYPEDSIGNATURES)
Smooth the grid-point `orography` in spectral space: transform to spectral, dampen the
highest `smoothing_fraction` of degrees with `SpeedyTransforms.spectral_smoothing!` (the
highest degree multiplied by `smoothing_strength`, `smoothing_power` of the Laplacian) and
transform back. The spectral round trip also truncates `orography` to the model's resolution.
Does nothing if `smoothing == false`."""
function smooth_orography!(
        orography::AbstractField,
        spectral_transform::AbstractSpectralTransform;
        smoothing::Bool = DEFAULT_OROGRAPHY_SMOOTHING.smoothing,
        smoothing_power::Real = DEFAULT_OROGRAPHY_SMOOTHING.smoothing_power,
        smoothing_strength::Real = DEFAULT_OROGRAPHY_SMOOTHING.smoothing_strength,
        smoothing_fraction::Real = DEFAULT_OROGRAPHY_SMOOTHING.smoothing_fraction,
    )
    smoothing || return orography
    orography_spectral = transform(orography, spectral_transform)

    # get trunc=lmax 0-based from size of the spectral orography, degree of harmonics to be truncated
    trunc = (size(orography_spectral, 1, as = Matrix) - 2)
    truncation = round(Int, trunc * (1 - smoothing_fraction))
    SpeedyTransforms.spectral_smoothing!(orography_spectral, smoothing_strength; power = smoothing_power, truncation)

    transform!(orography, orography_spectral, spectral_transform)
    return orography
end

export NoOrography

"""Orography with zero height in `orography`.
Will be initialized (back) to zero at initialize!.
$(TYPEDFIELDS)"""
@kwdef struct NoOrography{G} <: AbstractOrography
    "[OPTION] height [m] on grid-point space."
    orography::G
end

NoOrography(spectral_grid::SpectralGrid) = NoOrography(zeros(spectral_grid.GridVariable2D, spectral_grid.grid))

# set arrays to zero when initialized
function initialize!(O::NoOrography, ::AbstractModel)
    O.orography .= 0
    return nothing
end

export ManualOrography

"""Orography with (initially) zero height in `orography`.
Will not be changed at initialize! so can be changed at any time with set!
$(TYPEDFIELDS)"""
@kwdef struct ManualOrography{G} <: AbstractOrography
    "[OPTION] height [m] on grid-point space."
    orography::G
end

ManualOrography(spectral_grid::SpectralGrid) = ManualOrography(zeros(spectral_grid.GridVariable2D, spectral_grid.grid))

# deliberate don't touch the arrays in initialize, as they will be set by the user with set! before the model is run
initialize!(orog::ManualOrography, model::AbstractModel) = nothing

"""$(TYPEDSIGNATURES)
Set the orography `orography.orography` [m] to `v` (function, scalar, grid, ...) or add to it with
`add = true`. The resulting orography is then smoothed in spectral space by default with the smoothing parameters
of `orography` (see `smoothing_parameters`), which can be overwritten with the NamedTuple
`orography_smoothing`, see `orography_smoothing_parameters`, e.g.
`orography_smoothing = (enabled = false,)` to switch smoothing off."""
function set!(
        orography::AbstractOrography,
        v,                                      # new orography, function, scalar, grid, ...
        geometry::Geometry,
        spectral_transform::SpectralTransform;
        add::Bool = false,
        orography_smoothing::NamedTuple = (;),  # overwrite smoothing parameters of orography
    )
    set!(orography.orography, v, geometry, spectral_transform; add)
    smooth_orography!(orography.orography, spectral_transform; orography_smoothing_parameters(orography, orography_smoothing)...)
    return nothing
end

const OROGRAPHY_SMOOTHING_KEYS = (:enabled, :power, :strength, :fraction)

"""$(TYPEDSIGNATURES)
Smoothing parameters of `orography` (see `smoothing_parameters`) overwritten by those given in
the NamedTuple `orography_smoothing` with any of the keys `enabled` (Bool, smoothing on/off),
`power` (power of the Laplacian), `strength` (factor the highest degree is multiplied by)
and `fraction` (fraction of highest wavenumbers to smooth). Returns keyword arguments for
`smooth_orography!`."""
function orography_smoothing_parameters(orography::AbstractOrography, orography_smoothing::NamedTuple)
    unknown = setdiff(keys(orography_smoothing), OROGRAPHY_SMOOTHING_KEYS)
    isempty(unknown) || throw(ArgumentError("Unknown orography_smoothing keys $unknown, use any of $OROGRAPHY_SMOOTHING_KEYS."))
    defaults = smoothing_parameters(orography)
    return (
        smoothing = get(orography_smoothing, :enabled, defaults.smoothing),
        smoothing_power = get(orography_smoothing, :power, defaults.smoothing_power),
        smoothing_strength = get(orography_smoothing, :strength, defaults.smoothing_strength),
        smoothing_fraction = get(orography_smoothing, :fraction, defaults.smoothing_fraction),
    )
end

export ZonalRidge

"""Zonal ridge orography after Jablonowski and Williamson, 2006.
$(TYPEDFIELDS)"""
@kwdef struct ZonalRidge{NF, GridVariable2D} <: AbstractOrography

    "[OPTION] conversion from σ to Jablonowski's ηᵥ-coordinates"
    η₀::NF = 0.252

    "[OPTION] max amplitude of zonal wind [m/s] that scales orography height"
    u₀::NF = 35

    # FIELDS (to be initialized in initialize!)
    "height [m] on grid-point space."
    orography::GridVariable2D
end

function ZonalRidge(spectral_grid::SpectralGrid; kwargs...)
    (; NF, GridVariable2D, grid) = spectral_grid
    orography = zeros(GridVariable2D, grid)
    return ZonalRidge{NF, GridVariable2D}(; orography, kwargs...)
end

# function barrier
function initialize!(
        orog::ZonalRidge,
        model::AbstractModel
    )
    return initialize!(orog, model.planet, model.spectral_transform, model.geometry)
end

"""
$(TYPEDSIGNATURES)
Initialize the array `orography` in `orog` following
Jablonowski and Williamson, 2006."""
function initialize!(
        orog::ZonalRidge,
        P::AbstractPlanet,
        S::SpectralTransform,
        G::Geometry
    )

    (; radius, gravity, rotation) = P
    φ = G.latds                         # latitude for each grid point [˚N]

    (; orography, η₀) = orog
    u₀ = jet_speed(orog.u₀, rotation)       # easterly jet on a retrograde planet
    NF = eltype(orography)

    ηᵥ = (1 - η₀) * π / 2                     # ηᵥ-coordinate of the surface [1]
    A = NF(u₀ * cos(ηᵥ)^(3 / 2))            # amplitude [m/s]
    RΩ = NF(radius * rotation)              # [m/s]
    g⁻¹ = NF(inv(gravity))                  # inverse gravity [s²/m]

    arch = architecture(orography)
    worksize = (length(orography), 1)
    launch!(arch, RingGridWorkOrder, worksize, zonal_ridge_orography_kernel!, orography, φ, A, RΩ, g⁻¹)
    return nothing
end

@kernel inbounds = true function zonal_ridge_orography_kernel!(orography, latds, A, RΩ, g⁻¹)
    ij, _ = @index(Global, NTuple)
    φ = deg2rad(latds[ij])
    sinφ = sin(φ)
    cosφ = cos(φ)

    # Jablonowski & Williamson, 2006, eq. (7)
    orography[ij] = g⁻¹ * A * (A * (-2 * sinφ^6 * (cosφ^2 + 1 / 3) + 10 / 63) + (8 / 5 * cosφ^3 * (sinφ^2 + 2 / 3) - π / 4) * RΩ)
end

export EarthOrography

"""Earth's orography read from file, averaged onto the grid cells of the model grid,
and smoothed in spectral space (on by default).
$(TYPEDFIELDS)"""
@kwdef struct EarthOrography{NF, GridVariable2D} <: AbstractOrography
    "[OPTION] filename of orography"
    file::String = "orography.nc"

    "[OPTION] path to the folder containing the orography"
    path::String = joinpath("data", "boundary_conditions", file)

    "[OPTION] flag to check for orography in SpeedyWeatherAssets or locally"
    from_assets::Bool = true

    "[OPTION] SpeedyWeatherAssets version number"
    version::VersionNumber = DEFAULT_ASSETS_VERSION

    "[OPTION] NCDataset variable name"
    varname::String = "orog"

    "[OPTION] Grid the orography file comes on"
    FieldType::Type{<:AbstractField} = FullGaussianField

    "[OPTION] scale orography by a factor"
    scale::NF = 1.0

    "[OPTION] smooth the orography field in spectral space?"
    smoothing::Bool = true

    "[OPTION] power of Laplacian for smoothing"
    smoothing_power::NF = 1.0

    "[OPTION] highest degree l is multiplied by"
    smoothing_strength::NF = 0.1

    "[OPTION] fraction of highest wavenumbers to smooth"
    smoothing_fraction::NF = 0.05

    # FIELDS (to be initialized in initialize!)
    "[DERIVED] height [m] on grid-point space."
    orography::GridVariable2D
end

function EarthOrography(spectral_grid::SpectralGrid; kwargs...)
    (; NF, GridVariable2D, grid) = spectral_grid
    orography = zeros(GridVariable2D, grid)
    return EarthOrography{NF, GridVariable2D}(; orography, kwargs...)
end

# function barrier
function initialize!(
        orog::EarthOrography,
        model::AbstractModel
    )
    return initialize!(orog, model.planet, model.spectral_transform)
end

"""
$(TYPEDSIGNATURES)
Initialize the array `orography` in `orog` by reading the
orography field from file, averaging it onto the model's grid cells, scaling and
smoothing it.
"""
function initialize!(
        orog::EarthOrography,
        P::AbstractPlanet,
        S::AbstractSpectralTransform
    )

    (; orography, scale) = orog

    # load orography from file
    field = get_asset(
        orog.path;
        from_assets = orog.from_assets,
        name = orog.varname,
        ArrayType = orog.FieldType,
        FileFormat = NCDataset,
        version = orog.version
    )

    # average all high-resolution grid points within each grid cell of the model grid
    # (instead of interpolating which subsamples and can hit or miss individual peaks)
    # in the model's precision, on CPU then moved to the model's architecture
    NF = eltype(orography)
    orography_highres = Field(convert.(NF, field.data), field.grid)
    orography_cpu = on_architecture(CPU(), orography)
    RingGrids.grid_cell_average!(orography_cpu, orography_highres)
    orography .= on_architecture(architecture(orography), orography_cpu)
    orography .*= scale                     # scale orography (default 1)
    smooth_orography!(orography, S; smoothing_parameters(orog)...)
    return nothing
end
