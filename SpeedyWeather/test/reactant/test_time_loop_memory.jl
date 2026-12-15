# The compiled time loop (`time_steps!`, one program for all time steps of a run without output) needs the
# same memory for any number of time steps: no array in the optimized program has one row per time step.
# In the correctness group as `test_correctness.jl` compiles the time loop of every model already
# (`run!` without output), so that the compilations here only take seconds.

@testset "Time loop memory independent of the number of time steps: $ModelType" for ModelType in
    (BarotropicModel, ShallowWaterModel, PrimitiveDryModel, PrimitiveWetModel)

    simulation = initialize!(create_reactant_model(ModelType))
    n = 37      # > 4 so that the loop isn't unrolled, a prime unlikely to be the size of another dimension
    hlo = repr(@code_hlo compile_options = SpeedyWeather.reactant_compile_options() SpeedyWeather.time_steps!(simulation, n))
    @test occursin("stablehlo.while", hlo)
    @test !occursin("tensor<$(n)x", hlo)
end
