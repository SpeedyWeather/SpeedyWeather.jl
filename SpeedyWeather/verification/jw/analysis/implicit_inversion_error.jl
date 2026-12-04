#=
Accuracy of the inverse S⁻¹ of the semi-implicit operator S = I - ξ²λₗ(RL + UWᵀ) of the primitive
equations, for every degree l, in Float32 with the two methods the model uses:

- `invert_S_lu!`: LU with partial pivoting, on the CPU (used on the CPU and on CUDA.jl),
- `invert_S_gauss_jordan!`: Gauss-Jordan elimination without pivoting in a kernel (used on Reactant,
  where it runs inside the traced time step; the kernel runs on the CPU here),

both against the Float64 inverse of the same matrix S (built from the model's Float32 operators),
for the leapfrog time step 2Δt. Prints the largest relative error ‖S⁻¹ - exact‖/‖exact‖ over the
degrees and the largest condition number of S. CPU only, no GPU or Reactant needed.

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/analysis/implicit_inversion_error.jl
    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/analysis/implicit_inversion_error.jl --resolutions 64x8,512x24
=#

using ArgParse

const ARGUMENT_SETTINGS = ArgParseSettings(description = "Accuracy of the implicit operator's inverse, see the comment at the top.")
@add_arg_table! ARGUMENT_SETTINGS begin
    "--resolutions"
    help = "comma-separated truncation x layers"
    default = "64x8,64x24,256x8,256x24"
end
const ARGUMENTS = parse_args(ARGUMENT_SETTINGS)

using SpeedyWeather, LinearAlgebra, Printf
import SpeedyWeather: invert_S_lu!, invert_S_gauss_jordan!

function inversion_errors(truncation, nlayers)
    spectral_grid = SpectralGrid(; truncation, nlayers)
    model = PrimitiveDryModel(spectral_grid; dynamics_only = true, feedback = nothing)
    simulation = initialize!(model)
    run!(simulation, steps = 3)                         # the implicit solver is now set up for the leapfrog step 2Δt
    implicit = model.implicit
    ξ = implicit.centering * 2 * model.time_stepping.Δt / model.planet.radius

    invert_S_lu!(implicit, ξ)
    inverse_lu = copy(implicit.S⁻¹)
    invert_S_gauss_jordan!(implicit, ξ)
    inverse_gauss_jordan = copy(implicit.S⁻¹)
    invert_S_lu!(implicit, ξ)                           # leave the model as it was

    R, L, U, W = Float64.(implicit.R), Float64.(implicit.L), Float64.(implicit.U), Float64.(implicit.W)
    RL_UW = R * L .+ U * W'
    largest_error_lu, largest_error_gauss_jordan, degree_of_largest, largest_condition = 0.0, 0.0, 0, 0.0
    for l in 1:implicit.truncation                      # 1-based degree as in the model
        S = I - Float64(ξ)^2 * (-l * (l - 1)) * RL_UW
        exact = inv(S)
        error_lu = norm(inverse_lu[l, :, :] .- exact) / norm(exact)
        error_gauss_jordan = norm(inverse_gauss_jordan[l, :, :] .- exact) / norm(exact)
        if error_gauss_jordan > largest_error_gauss_jordan
            largest_error_gauss_jordan, degree_of_largest = error_gauss_jordan, l - 1
        end
        largest_error_lu = max(largest_error_lu, error_lu)
        largest_condition = max(largest_condition, cond(S))
    end
    @printf(
        "T%-4d L%-3d  largest |S⁻¹ - exact|/|exact|:  LU with pivoting %.2e   Gauss-Jordan %.2e (degree %d)   largest cond(S) %.1e\n",
        truncation, nlayers, largest_error_lu, largest_error_gauss_jordan, degree_of_largest, largest_condition
    )
    return nothing
end

for resolution in split(ARGUMENTS["resolutions"], ',')
    truncation, nlayers = parse.(Int, split(resolution, 'x'))
    inversion_errors(truncation, nlayers)
end
