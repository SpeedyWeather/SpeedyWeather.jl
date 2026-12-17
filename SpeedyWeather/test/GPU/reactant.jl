# Reactant on the GPU: the BarotropicModel steps without NaNs. Not a correctness test (too expensive
# here, see test/reactant for the correctness tests on Reactant's CPU backend). A standard model run,
# Reactant raises the kernels by default (raise = true) in `initialize!` (`@maybe_jit`) and `run!`

using Reactant, CUDA # we need CUDA even on other devices for the kernel raising

Reactant.set_default_backend("gpu")

@testset "Reactant GPU: BarotropicModel with $Transform steps without NaNs" for Transform in (MatrixSpectralTransform, SpectralTransform)
    spectral_grid = SpectralGrid(architecture = SpeedyWeather.ReactantDevice(), nlayers = 1)
    spectral_transform = Transform(spectral_grid)
    model = BarotropicModel(spectral_grid; spectral_transform, feedback = nothing)
    simulation = initialize!(model)
    run!(simulation, steps = 10)

    @test !any(isnan, on_architecture(SpeedyWeather.CPU(), simulation.variables.prognostic.vorticity))
end

# Some GPUs run Float32 matrix products in a reduced precision by default (TF32 on Nvidia GPUs), which rounds the
# zonal means of a field with a large mean in the transform (errors of 0.1 for a mean of 250). The matrix products
# of the SpectralTransform are in full precision by default: the errors are those of Float32.
@testset "Reactant GPU: SpectralTransform in full precision" begin
    arch = SpeedyWeather.ReactantDevice()
    spectral_grid = SpectralGrid(architecture = arch, nlayers = 1)
    spectral_grid_cpu = SpectralGrid(nlayers = 1)
    S = SpectralTransform(spectral_grid)
    S_cpu = SpectralTransform(spectral_grid_cpu)
    @test S.full_precision

    field_cpu = rand(Float32, spectral_grid_cpu.grid) .+ 250
    coeffs_cpu = transform(field_cpu, S_cpu)
    field_back_cpu = transform(coeffs_cpu, S_cpu)
    coeffs = transform(on_architecture(arch, field_cpu), S)
    field_back = transform(on_architecture(arch, coeffs_cpu), S)

    @test real(Array(coeffs.data)[1]) ≈ real(coeffs_cpu.data[1]) rtol = 1.0e-6     # the global mean
    @test maximum(abs, Array(field_back.data) .- field_back_cpu.data) < 2.5e-3      # 1e-5 of the mean
end

# `fill_fused_parents!`, `fused_members` and `variables_on_cpu` are defined in copy_variables.jl
@testset "Reactant GPU: deepcopy keeps every fused variable a view of its copied parent" begin
    spectral_grid = SpectralGrid(architecture = SpeedyWeather.ReactantDevice())
    vars = Variables(PrimitiveWetModel(spectral_grid; feedback = nothing))
    # mark the original's parents with 1000 + i before the deepcopy, so the copy starts with these values
    members = fused_members(fill_fused_parents!(vars, 1000), 1000)
    @test !isempty(members)

    # mark the copy's parents with 2000 + i: a view of a copied parent then holds 2000 + i, a detached
    # copy of a fused variable still the 1000 + i it was copied with
    copied = deepcopy(vars)
    fill_fused_parents!(copied, 2000)
    @test fused_members(copied, 2000) == members    # every fused variable of the copy is a view of its parent
    @test fused_members(vars, 1000) == members      # the original still holds 1000 + i: no shared memory
end

# TODO: too expensive to run in CI at the moment
#=
@testset "Reactant GPU: PrimitiveWetModel with $Transform steps without NaNs" for Transform in (SpectralTransform, ) # SpectralTransform
    spectral_grid = SpectralGrid(architecture = SpeedyWeather.ReactantDevice())
    spectral_transform = Transform(spectral_grid)
    model = PrimitiveWetModel(spectral_grid; spectral_transform, feedback = nothing)
    simulation = initialize!(model)
    run!(simulation, steps = 10)

    (; prognostic) = simulation.variables
    for name in (:vorticity, :divergence, :temperature, :humidity, :pressure)
        @test !any(isnan, on_architecture(SpeedyWeather.CPU(), getproperty(prognostic, name)))
    end
end
=#

@testset "Reactant GPU: copy! between CPU and Reactant variables" begin
    model = PrimitiveWetModel(SpectralGrid(); feedback = nothing)
    simulation = initialize!(model)
    run!(simulation, steps = 3)                     # non-trivial data in all groups
    vars = simulation.variables
    reference = variables_on_cpu(vars)

    reactant_model = PrimitiveWetModel(SpectralGrid(architecture = SpeedyWeather.ReactantDevice()); feedback = nothing)
    vars_reactant = copy!(Variables(reactant_model), vars)  # CPU → Reactant
    @test variables_on_cpu(vars_reactant) == reference
    vars_back = copy!(Variables(model), vars_reactant)      # Reactant → CPU
    @test variables_on_cpu(vars_back) == reference
end

@testset "Reactant GPU: on_architecture keeps every fused variable a view of its transferred parent" for (from, to) in ((SpeedyWeather.CPU(), SpeedyWeather.ReactantDevice()), (SpeedyWeather.ReactantDevice(), SpeedyWeather.CPU()))
    vars = Variables(PrimitiveWetModel(SpectralGrid(architecture = from); feedback = nothing))
    # mark the original's parents with 1000 + i, so the transferred variables start with these values
    members = fused_members(fill_fused_parents!(vars, 1000), 1000)
    @test !isempty(members)

    # mark the transferred parents with 2000 + i: their views then hold 2000 + i, detached variables 1000 + i
    transferred = on_architecture(to, vars)
    fill_fused_parents!(transferred, 2000)
    @test fused_members(transferred, 2000) == members  # every fused variable is a view of its transferred parent
    @test fused_members(vars, 1000) == members          # the original still holds 1000 + i: no shared memory
end
