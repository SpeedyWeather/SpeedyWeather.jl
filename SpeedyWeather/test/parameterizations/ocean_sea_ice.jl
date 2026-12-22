using Dates

@testset "Ocean and sea ice models" begin

    spectral_grid = SpectralGrid(truncation = 32, nlayers = 5)

    # just test that these parameters can be set
    SlabOcean(spectral_grid)
    ThermodynamicSeaIce(spectral_grid, freezing_temperature = 273.15)

    @testset for OceanModel in (
            SeasonalOceanClimatology,
            ConstantOceanClimatology,
            AquaPlanet,
            SlabOcean,
            PrescribedOcean,
        )

        @testset for SeaIceModel in (
                ThermodynamicSeaIce,
                PrescribedSeaIce,
                SeasonalSeaIceClimatology,
                Nothing,
            )

            ocean = OceanModel(spectral_grid)
            sea_ice = SeaIceModel(spectral_grid)
            albedo = OceanLandAlbedo(ocean = OceanSeaIceAlbedo(spectral_grid), land = AlbedoClimatology(spectral_grid))

            model = PrimitiveDryModel(spectral_grid; ocean, sea_ice, albedo)
            model.feedback.verbose = false
            simulation = initialize!(model, time = DateTime(2000, 5, 1))

            # PrescribedOcean does not initialize SST set to something reasonable if it is all zeros
            if all(simulation.variables.prognostic.ocean.sea_surface_temperature .== 0)
                simulation.variables.prognostic.ocean.sea_surface_temperature .= 285
            end

            run!(simulation, period = Day(1))

            @test simulation.model.feedback.nans_detected == false
            @test haskey(simulation.variables.prognostic.ocean, :sea_surface_temperature)

            @test ArrayDimensions.hastime(simulation.variables.prognostic.ocean.sea_surface_temperature) == (ocean isa SpeedyWeather.AbstractDynamicOcean)
            sst = get_step(simulation.variables.prognostic.ocean.sea_surface_temperature, 1)
            @test ndims(sst) == 1
            @test all(0 .<= sst .<= 330)

            if sea_ice isa Nothing
                @test !haskey(simulation.variables.prognostic.ocean, :sea_ice_concentration)
            else
                @test ArrayDimensions.hastime(simulation.variables.prognostic.ocean.sea_ice_concentration) == (sea_ice isa SpeedyWeather.AbstractDynamicSeaIce)
                sic = get_step(simulation.variables.prognostic.ocean.sea_ice_concentration, 1)
                @test ndims(sic) == 1
                @test all(0 .<= sic .<= 1)
            end
        end
    end
end

@testset "Seasonal sea ice climatology" begin
    @testset for NF in (Float32, Float64)
        spectral_grid = SpectralGrid(; NF, truncation = 32, nlayers = 8)
        sea_ice = SeasonalSeaIceClimatology(spectral_grid)
        model = PrimitiveWetModel(spectral_grid; sea_ice)     # with the default SlabOcean
        model.feedback.verbose = false
        simulation = initialize!(model, time = DateTime(2000, 3, 1))
        (; variables) = simulation
        sic = variables.prognostic.ocean.sea_ice_concentration.data
        monthly = sea_ice.monthly_concentration.data
        land = model.land_sea_mask.land_fraction.data .== 1

        # inside GPU kernels only prescribed sea ice without the climatology and file options
        @test SpeedyWeather.Adapt.adapt(Array, sea_ice) === PrescribedSeaIce()

        @test eltype(sic) == NF
        @test all(isfinite, monthly)
        @test all(0 .<= monthly .<= 1)
        @test all(iszero, monthly[land, :])

        # on the first of a month (interpolation weight 0) that month's climatology
        @test sic == monthly[:, 3]

        # seasonal cycle of the sea ice area per hemisphere, March (north winter, south summer)
        # vs September (north summer, south winter)
        grid = spectral_grid.grid
        solid_angles = RingGrids.get_solid_angles(grid)
        cell_solid_angle = zeros(RingGrids.get_npoints(grid))
        for (j, ring) in enumerate(RingGrids.eachring(grid))
            cell_solid_angle[ring] .= solid_angles[j]
        end
        _, latds = RingGrids.get_londlatds(grid)
        north, south = latds .> 0, latds .< 0
        area(month, hemisphere) = sum(monthly[hemisphere, month] .* cell_solid_angle[hemisphere])
        march, september = 3, 9
        @test area(september, north) < area(march, north)       # north summer < north winter
        @test area(march, south) < area(september, south)       # south summer < south winter
        @test area(september, north) < area(september, south)   # north summer < south winter
        @test area(march, south) < area(march, north)           # south summer < north winter

        # a short run stays finite and the concentration in [0, 1]
        run!(simulation, period = Day(1))
        @test simulation.model.feedback.nans_detected == false
        @test all(0 .<= sic .<= 1)

        # mid-month between the two months' climatologies
        time = DateTime(2000, 3, 16)
        variables.prognostic.clock.time = time
        SpeedyWeather.timestep!(variables, sea_ice, model)
        this_month, next_month, weight = SpeedyWeather.monthly_interpolation(time, NF)
        @test (this_month, next_month) == (3, 4)
        @test 0 < weight < 1
        @test sic ≈ (1 - weight) .* monthly[:, 3] .+ weight .* monthly[:, 4]
        @test all(min.(monthly[:, 3], monthly[:, 4]) .- eps(NF) .<= sic .<= max.(monthly[:, 3], monthly[:, 4]) .+ eps(NF))
        @test all(0 .<= sic .<= 1)
        @test all(iszero, sic[land])
    end
end

@testset "Monthly interpolation of climatologies" begin
    # months and weight as computed with Dates' month arithmetic, 2000 is a leap year
    times = DateTime(2000, 1, 1):Hour(13):DateTime(2002, 1, 1)
    @test all(times) do time
        this_month, next_month, weight = SpeedyWeather.monthly_interpolation(time)
        this_month == Dates.month(time) && next_month == mod1(this_month + 1, 12) &&
            weight == Dates.days(time - Dates.firstdayofmonth(time)) / Dates.daysinmonth(time)
    end
    @test SpeedyWeather.monthly_interpolation(DateTime(2000, 2, 29, 12)) == (2, 3, 28 / 29)
    @test SpeedyWeather.monthly_interpolation(DateTime(2001, 12, 31, 23)) == (12, 1, 30 / 31)
    @test SpeedyWeather.monthly_interpolation(DateTime(2100, 2, 15)) == (2, 3, 14 / 28)  # not a leap year

    # weight in the precision of the interpolated variable, as it's a kernel argument (no Float64 on Metal)
    @test SpeedyWeather.monthly_interpolation(DateTime(2000, 2, 29, 12), Float32) === (2, 3, 28.0f0 / 29.0f0)
end

@testset "Coastal ocean initial conditions without land fallback" begin
    # the SST climatology is NaN over land, coastal ocean points have to interpolate from the
    # surrounding ocean, not fall back to the land value. Excluding the Antarctic ice shelves
    # (Ross, Weddell Sea), ocean in the land-sea mask but without any SST data nearby
    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)
    model = PrimitiveWetModel(spectral_grid)
    simulation = initialize!(model)
    (; sea_surface_temperature) = simulation.variables.prognostic.ocean
    _, latds = RingGrids.get_londlatds(spectral_grid.grid)
    mostly_ocean = (model.land_sea_mask.land_fraction.data .<= 0.5) .& (latds .> -75)
    @test !any(sea_surface_temperature.data[mostly_ocean, :] .== model.ocean.land_temperature)
end
