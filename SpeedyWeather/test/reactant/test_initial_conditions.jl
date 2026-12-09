# Initial conditions on Reactant, applied to the variables of a model that is created but not initialized.
# One model per model type: `ConstantPressure` only acts on primitive equation models (surface pressure),
# `RandomWaves` only on the shallow water model (interface displacement η)

# the first step of a variable's data on the host
host_first_step(var) = selectdim(Array(var.data), ndims(var.data), 1)

# Spectral variables set to a constant from a number, e.g. by `ConstantPressure` (also part of `StartFromRest`):
# the l = m = 0 coefficient was assigned through a view of the data, which Reactant compiles to scalar indexing
@testset "ConstantPressure and set! from a number (Reactant)" begin
    model = create_reactant_model(PrimitiveDryModel)
    variables = Variables(model)
    norm_sphere = model.spectral_transform.norm_sphere

    initialize!(variables, ConstantPressure(), model)       # surface (2D) variable
    set!(variables, model; temperature = 250)               # 3D variable
    set!(variables, model; temperature = 30, add = true)

    # only the l = m = 0 coefficient is non-zero (in every layer)
    pressure = host_first_step(variables.prognostic.pressure)
    @test pressure[1] ≈ norm_sphere * log(model.atmosphere.reference_pressure)
    @test all(iszero, pressure[2:end])

    temperature = host_first_step(variables.prognostic.temperature)
    @test all(temperature[1, :] .≈ norm_sphere * 280)
    @test all(iszero, temperature[2:end, :])
end

# RandomWaves converted a matrix on the device into a LowerTriangularMatrix (only implemented for a CPU Matrix)
# and scaled the waves with `extrema` (a reduction to a tuple, which Reactant can't compile)
@testset "RandomWaves (Reactant)" begin
    model = create_reactant_model(ShallowWaterModel)
    variables = Variables(model)
    initial_conditions = RandomWaves(model.spectral_grid)
    initialize!(variables, initial_conditions, model)

    # random waves only with degrees lmin+1:lmax+1 (1-based)
    (; amplitude, lmin, lmax) = initial_conditions
    η = get_step(variables.prognostic.η, 1)
    η_host = Array(η.data)
    l = Array(η.spectrum.l_indices)
    waves = lmin .< l .<= lmax + 1
    @test all(isfinite, η_host)
    @test all(!iszero, η_host[waves])
    @test all(iszero, η_host[.!waves])

    # scaled so that the largest displacement on the grid is the amplitude
    η_grid = transform(η, model.spectral_transform)
    @test maximum(abs, Array(η_grid.data)) ≈ amplitude rtol = 1.0e-4
end
