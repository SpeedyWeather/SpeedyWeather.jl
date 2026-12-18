# default parameters for spectral smoothing of grid fields, also the orography defaults
const DEFAULT_SPECTRAL_SMOOTHING = (
    enabled = true,
    power = 1.0,
    strength = 0.1,
    fraction = 0.05,
)

"""$(TYPEDSIGNATURES)
Overwrite the smoothing parameters `defaults` with those in `smoothing`, any subset of the keys
`enabled`, `power`, `strength`, `fraction` (see `spectral_smoothing_grid!`), unknown keys throw an error."""
function merge_smoothing_parameters(defaults::NamedTuple, smoothing::NamedTuple)
    valid = keys(DEFAULT_SPECTRAL_SMOOTHING)
    unknown = setdiff(keys(smoothing), valid)
    isempty(unknown) || throw(ArgumentError("Unknown smoothing parameters $unknown, use any of $valid."))
    return merge(defaults, smoothing)
end

"""$(TYPEDSIGNATURES)
Smooth the grid `field` (any number of layers) in spectral space: transform to spectral,
dampen the highest degrees with `SpeedyTransforms.spectral_smoothing!` and transform back.
The spectral round trip also truncates `field` to the resolution of `spectral_transform`.
Keyword arguments
- `enabled`: smooth at all? Does nothing if `false`.
- `power`: power of the Laplacian used for smoothing, higher is more scale-selective.
- `strength`: factor the degree at which smoothing reaches full strength is multiplied by,
  smaller is stronger smoothing, `1` is no smoothing.
- `fraction`: fraction of the highest degrees that are fully removed, larger is stronger smoothing.
"""
function spectral_smoothing_grid!(
        field::AbstractField,
        spectral_transform::AbstractSpectralTransform;
        enabled::Bool = DEFAULT_SPECTRAL_SMOOTHING.enabled,
        power::Real = DEFAULT_SPECTRAL_SMOOTHING.power,
        strength::Real = DEFAULT_SPECTRAL_SMOOTHING.strength,
        fraction::Real = DEFAULT_SPECTRAL_SMOOTHING.fraction,
    )
    enabled || return field
    field_spectral = transform(field, spectral_transform)

    # get trunc=lmax 0-based from size of the spectral field, degree of harmonics to be truncated
    trunc = (size(field_spectral, 1, as = Matrix) - 2)
    truncation = round(Int, trunc * (1 - fraction))
    SpeedyTransforms.spectral_smoothing!(field_spectral, strength; power, truncation)

    transform!(field, field_spectral, spectral_transform)
    return field
end
