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

    # EarthOrography: grid-cell average, not smoothed by default, no negative heights
    model = ShallowWaterModel(spectral_grid)
    initialize!(model.orography, model)
    averaged = copy(model.orography.orography)
    @test minimum(averaged) >= 0
    @test maximum(averaged) > 4000

    # optional spectral smoothing changes it
    model_smooth = ShallowWaterModel(spectral_grid; orography = EarthOrography(spectral_grid, smoothing = true))
    initialize!(model_smooth.orography, model_smooth)
    @test averaged != model_smooth.orography.orography
    @test maximum(model_smooth.orography.orography) < maximum(averaged)

    # set! does not smooth by default, also for orographies without smoothing parameters
    plateau(λ, φ) = (φ > 75 && λ < 60) ? 4000 : 0
    for orography in (EarthOrography(spectral_grid), ManualOrography(spectral_grid))
        model = ShallowWaterModel(spectral_grid; orography)
        h = model.orography.orography

        set!(model, orography = plateau)        # field as given
        @test maximum(h) == 4000
        @test minimum(h) == 0

        # switch smoothing on
        set!(model, orography = plateau, smoothing = true)
        @test maximum(h) != 4000
        @test any(h .< 0)                       # Gibbs ripples from the spectral round trip

        # stronger smoothing dampens more
        default_max = maximum(h)
        set!(model, orography = plateau, smoothing = true, smoothing_fraction = 0.5, smoothing_strength = 0.01)
        @test maximum(h) < default_max
    end

    # parameters
    @test SpeedyWeather.smoothing_parameters(EarthOrography(spectral_grid, smoothing_power = 2)).smoothing_power == 2
    @test SpeedyWeather.smoothing_parameters(ManualOrography(spectral_grid)) == SpeedyWeather.DEFAULT_OROGRAPHY_SMOOTHING
    @test SpeedyWeather.DEFAULT_OROGRAPHY_SMOOTHING.smoothing == false
end
