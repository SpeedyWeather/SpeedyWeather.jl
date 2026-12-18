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
    model_raw = ShallowWaterModel(spectral_grid; orography = EarthOrography(spectral_grid, smoothing = false))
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
    @test SpeedyWeather.smoothing_parameters(EarthOrography(spectral_grid, smoothing_power = 2)).smoothing_power == 2
    @test SpeedyWeather.smoothing_parameters(ManualOrography(spectral_grid)) == SpeedyWeather.DEFAULT_OROGRAPHY_SMOOTHING
    @test SpeedyWeather.DEFAULT_OROGRAPHY_SMOOTHING.smoothing == true

    # orography_smoothing NamedTuple overwrites only the given parameters
    orography = EarthOrography(spectral_grid, smoothing_power = 2)
    parameters = SpeedyWeather.orography_smoothing_parameters(orography, (strength = 0.5,))
    @test parameters == (smoothing = true, smoothing_power = 2, smoothing_strength = 0.5, smoothing_fraction = orography.smoothing_fraction)
    @test SpeedyWeather.orography_smoothing_parameters(orography, (enabled = false,)).smoothing == false
    @test_throws ArgumentError SpeedyWeather.orography_smoothing_parameters(orography, (smoothing_power = 2,))
end
