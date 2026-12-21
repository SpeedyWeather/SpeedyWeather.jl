@testset "Orographies" begin
    @testset for Orography in (EarthOrography, ZonalRidge)
        spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
        orography = Orography(spectral_grid)
        model = PrimitiveWetModel(spectral_grid; orography)
        initialize!(model.orography, model)

        @test any(model.orography.orography .!= 0)
        @test !hasfield(typeof(model.orography), :surface_geopotential)
    end
end

@testset "Orography smoothing" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 1)

    # EarthOrography: grid-cell average without smoothing has no negative heights
    model_raw = ShallowWaterModel(spectral_grid; orography = EarthOrography(spectral_grid, smoothing = (enabled = false,)))
    initialize!(model_raw.orography, model_raw)
    averaged = copy(model_raw.orography.orography)
    @test minimum(averaged) >= 0
    @test maximum(averaged) > 4000

    # smoothed by default, which lowers the peaks
    model = ShallowWaterModel(spectral_grid)
    initialize!(model.orography, model)
    @test averaged != model.orography.orography
    @test maximum(model.orography.orography) < maximum(averaged)

    # set! smooths by default, also for orographies without smoothing parameters
    plateau(λ, φ) = (φ > 75 && λ < 60) ? 4000 : 0
    for orography in (EarthOrography(spectral_grid), ManualOrography(spectral_grid))
        model = ShallowWaterModel(spectral_grid; orography)
        h = model.orography.orography

        set!(model, orography = plateau)
        @test maximum(h) != 4000                # smoothed, no longer the field as given
        @test any(h .< 0)                       # Gibbs ripples from the spectral round trip

        # switch smoothing off: field as given
        set!(model, orography = plateau, orography_smoothing = (enabled = false,))
        @test maximum(h) == 4000
        @test minimum(h) == 0

        # stronger smoothing dampens more
        set!(model, orography = plateau)
        default_max = maximum(h)
        set!(model, orography = plateau, orography_smoothing = (fraction = 0.5, strength = 0.01))
        @test maximum(h) < default_max
    end

    # parameters
    @test SpeedyWeather.smoothing_parameters(EarthOrography(spectral_grid, smoothing = (power = 2,))).power == 2
    @test SpeedyWeather.smoothing_parameters(ManualOrography(spectral_grid)) == SpeedyWeather.DEFAULT_SPECTRAL_SMOOTHING
    @test SpeedyWeather.DEFAULT_SPECTRAL_SMOOTHING.enabled == true

    # orography_smoothing NamedTuple overwrites only the given parameters
    orography = EarthOrography(spectral_grid, smoothing = (power = 2,))
    parameters = SpeedyWeather.orography_smoothing_parameters(orography, (strength = 0.5,))
    @test parameters == (enabled = true, power = 2, strength = 0.5, fraction = orography.smoothing.fraction)
    @test SpeedyWeather.orography_smoothing_parameters(orography, (enabled = false,)).enabled == false
    @test_throws ArgumentError SpeedyWeather.orography_smoothing_parameters(orography, (smoothing_power = 2,))
    @test_throws ArgumentError EarthOrography(spectral_grid, smoothing = (smoothing_power = 2,))
    @test EarthOrography(spectral_grid).smoothing == SpeedyWeather.DEFAULT_SPECTRAL_SMOOTHING
end

@testset "Spectral smoothing of grid fields" begin
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 3)
    S = SpectralTransform(spectral_grid)
    field = rand(spectral_grid.GridVariable3D, spectral_grid.grid, spectral_grid.nlayers)
    original = copy(field)

    # disabled: unchanged
    SpeedyWeather.spectral_smoothing_grid!(field, S, enabled = false)
    @test field == original

    # smoothing reduces the variance of noise in every layer, more for stronger smoothing
    SpeedyWeather.spectral_smoothing_grid!(field, S)
    strong = copy(original)
    SpeedyWeather.spectral_smoothing_grid!(strong, S, strength = 0.01, fraction = 0.5)
    for k in 1:spectral_grid.nlayers
        variance(x) = sum(abs2, x .- sum(x) / length(x))
        @test variance(field[:, k]) < variance(original[:, k])
        @test variance(strong[:, k]) < variance(field[:, k])
    end

    # strength = 1 and fraction = 0 is only a spectral round trip, which a smooth field survives
    smooth = zeros(spectral_grid.GridVariable2D, spectral_grid.grid)
    smooth .= cosd.(Geometry(spectral_grid).latds) .^ 2
    roundtrip = SpeedyWeather.spectral_smoothing_grid!(copy(smooth), S, strength = 1, fraction = 0)
    @test roundtrip ≈ smooth rtol = 1.0e-3
end
