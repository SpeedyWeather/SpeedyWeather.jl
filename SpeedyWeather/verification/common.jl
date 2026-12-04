# Shared by `jw/run.jl` (writing results) and the comparison scripts (reading them): file names and
# format, area weights, norms. Also the perturbation and metadata of `jw/run.jl`.
# Nothing in here is variant-specific, see `variants.jl` for that.
#
# FILE FORMAT. One run writes two files into `<results-dir>/<case>_T<truncation>L<nlayers>/`:
#   <run>.json  metadata (see `run.jl`) and the snapshot times
#   <run>.bin   the snapshot fields as raw little-endian Float32, column-major array of size
#               (npoints, nfields, nsnapshots) in the order of the native (unrotated) grid, exactly
#               the model's values (no unit conversion, which would round). The fields and their
#               scaling are listed in the JSON under "fields", the size under "binary".
# <run> is the variant name, with `_seed<N>` appended for a run with a perturbed initial state.

import JSON3, Dates, Statistics, LinearAlgebra, Random

run_name(variant::AbstractString, seed::Integer) = seed == 0 ? String(variant) : "$(variant)_seed$(seed)"
resolution_name(truncation::Integer, nlayers::Integer) = "T$(truncation)L$(nlayers)"
results_subdir(results_dir, case, truncation, nlayers) =
    joinpath(results_dir, "$(case)_$(resolution_name(truncation, nlayers))")

# AREA WEIGHTS: the solid angle of every grid point (one value per ring from RingGrids, repeated
# for all points of the ring), on a CPU grid rebuilt from its type name and nlat_half
function area_weights(grid_type::AbstractString, nlat_half::Integer)
    Grid = getfield(RingGrids, Symbol(grid_type))
    grid = Grid(nlat_half)
    solid_angles = RingGrids.get_solid_angles(grid)
    weights = zeros(Float64, RingGrids.get_npoints(grid))
    for (j, ring) in enumerate(RingGrids.eachring(grid))
        weights[ring] .= solid_angles[j]
    end
    return weights
end

"""Area-weighted root mean square of `x` (e.g. a difference), weights `w` per grid point."""
l2_area(x::AbstractVector, w::AbstractVector) = sqrt(sum(w .* abs2.(x)) / sum(w))

"""Area-weighted mean of `x`, weights `w` per grid point."""
mean_area(x::AbstractVector, w::AbstractVector) = sum(w .* x) / sum(w)

# READING RESULTS
"""Read the metadata (as a Dict) and the fields (npoints × nfields × nsnapshots, only the
snapshots written so far) of a run from its JSON file."""
function read_run(json_path::AbstractString)
    meta = JSON3.read(read(json_path, String), Dict{String, Any})
    binary = meta["binary"]
    npoints, nfields = binary["npoints"], binary["nfields"]
    nsnapshots = meta["snapshots"]["count"]
    data = Array{Float32}(undef, npoints, nfields, nsnapshots)
    open(joinpath(dirname(json_path), binary["file"])) do io
        read!(io, data)
    end
    ENDIAN_BOM == 0x04030201 || (data .= ltoh.(data))  # files are little endian
    return meta, data
end

"""The field `name` of all snapshots (npoints × nsnapshots) in Float64, divided by its scale."""
function field_of_run(meta, data, name::AbstractString)
    index = findfirst(field -> field["name"] == name, meta["fields"])
    isnothing(index) && error("No field $name in run $(meta["run"]).")
    return Float64.(data[:, index, :]) ./ meta["fields"][index]["scale"]
end

# PERTURBATION of the initial state for the noise floor
"""
Add a random perturbation to the initial spectral vorticity (time step 1 of the prognostic
variable) of every layer: `amplitude ⋅ σₖ ⋅ ξ` with `σₖ = ‖ζₖ‖ / √N` per layer `k` and standard
normal complex `ξ` (real for the zonal order m = 0), on the `N` harmonics of degrees 1 to the
truncation (not the global mean, l = 0, and not the extra degree of the spectrum, which stay
zero). The perturbation therefore has a norm of about `amplitude ⋅ ‖ζₖ‖` in every layer.
Computed in Float64 on the host, rounded to the model's number format and copied back. Returns
the realised relative perturbation ‖ζ' - ζ‖ / ‖ζ‖ (all layers) after rounding."""
function perturb_vorticity!(simulation, seed::Integer, amplitude::Real)
    vorticity = simulation.variables.prognostic.vorticity
    (; lmax, mmax) = vorticity.spectrum      # 1-based, lmax includes the extra degree
    data = Array(vorticity.data)            # (harmonics, layers, time steps) on the host
    NF = real(eltype(data))
    nharmonics, nlayers = size(data, 1), size(data, 2)

    # degree l and order m (1-based) of every harmonic in storage order: m = 1..mmax, l = m..lmax
    lm_pairs = [(l, m) for m in 1:mmax for l in m:lmax]
    length(lm_pairs) == nharmonics || error("Unexpected spectral storage: $(length(lm_pairs)) ≠ $nharmonics harmonics.")
    perturbed = [2 <= l <= lmax - 1 for (l, m) in lm_pairs]     # degrees 1..truncation
    zonal = [m == 1 for (l, m) in lm_pairs]

    rng = Random.Xoshiro(seed)
    original = copy(data)
    for k in 1:nlayers
        ζ = ComplexF64.(data[:, k, 1])
        σ = LinearAlgebra.norm(ζ) / sqrt(count(perturbed))
        for i in eachindex(ζ)
            perturbed[i] || continue
            ξ = zonal[i] ? complex(randn(rng)) : randn(rng, ComplexF64)   # E|ξ|² = 1 either way
            ζ[i] += amplitude * σ * ξ
        end
        data[:, k, 1] .= Complex{NF}.(ζ)
    end
    copyto!(vorticity.data, data)
    Array(vorticity.data) == data || error("The perturbation did not arrive in the model's vorticity.")
    return LinearAlgebra.norm(ComplexF64.(data[:, :, 1]) .- original[:, :, 1]) / LinearAlgebra.norm(ComplexF64.(original[:, :, 1]))
end

# METADATA
function git_info(directory)
    git(arguments...) = try
        strip(read(Cmd(`git -C $directory $arguments`), String))
    catch
        "unknown"
    end
    modified = git("status", "--porcelain", "--untracked-files=no")
    return Dict(
        "commit" => git("rev-parse", "HEAD"),
        "branch" => git("rev-parse", "--abbrev-ref", "HEAD"),
        "modified_tracked_files" => isempty(modified) ? String[] : split(modified, '\n'),
    )
end

# versions of these packages, if loaded
const RECORDED_PACKAGES = (
    "SpeedyWeather", "SpeedyTransforms", "RingGrids", "LowerTriangularArrays", "SpeedyWeatherInternals",
    "KernelAbstractions", "GPUArrays", "FFTW", "NNlib", "CUDA", "cuDNN", "Reactant", "Reactant_jll",
    "AMDGPU", "Metal",
)

function package_versions()
    versions = Dict{String, String}()
    for (id, mod) in Base.loaded_modules
        id.name in RECORDED_PACKAGES || continue
        version = pkgversion(mod)
        versions[id.name] = isnothing(version) ? "unknown" : string(version)
    end
    return versions
end

# options of a spectral transform: its scalar fields (sizes, precision, graphs, ...) and the number
# of bands of fields holding bands (`legendre_bands`, `dft_bands`: `nothing` means 0 bands)
function transform_options(transform)
    options = Dict{String, Any}("type" => string(nameof(typeof(transform))))
    for name in fieldnames(typeof(transform))
        value = getfield(transform, name)
        if value isa Union{Bool, Integer, AbstractFloat, Symbol, AbstractString}
            options[string(name)] = value isa Symbol ? string(value) : value
        elseif isnothing(value) && endswith(string(name), "_bands")
            options[string(name)] = 0
        elseif hasproperty(value, :bands) && getproperty(value, :bands) isa AbstractVector
            options[string(name)] = length(value.bands)
        end
    end
    return options
end

# write JSON atomically (write to a temporary file, then move), so a reader never sees half a file
function write_json(path, object)
    temporary = path * ".tmp"
    open(temporary, "w") do io
        JSON3.pretty(io, JSON3.write(object))
        println(io)
    end
    mv(temporary, path; force = true)
    return path
end
