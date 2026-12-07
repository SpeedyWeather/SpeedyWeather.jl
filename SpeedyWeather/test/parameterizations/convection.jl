@testset "Convection" begin

    spectral_grid = SpectralGrid(truncation = 32, nlayers = 8)

    @testset for Convection in (
            Nothing,
            BettsMillerConvection,
            BettsMillerDryConvection,
            ConvectiveHeating,
        )

        @testset for Model in (
                PrimitiveDryModel,
                PrimitiveWetModel,
            )

            # that combination is not defined
            if ~(Convection == BettsMillerConvection && Model == PrimitiveDryModel)
                convection = Convection(spectral_grid)
                model = Model(spectral_grid; convection)
                model.feedback.verbose = false
                simulation = initialize!(model)

                run!(simulation, steps = 36)
            end
        end
    end

    @testset "Betts-Miller relaxation time resolution scaling" begin
        for truncation in (32, 64, 128)
            SG = SpectralGrid(; truncation, nlayers = 8)
            @test SpeedyWeather.relaxation_time(BettsMillerConvection(SG)) ≈ 4 * 3600 * 32 / truncation  # default: scaled
            convection = BettsMillerConvection(SG; resolution_scaling = false)
            @test SpeedyWeather.relaxation_time(convection) == 4 * 3600                                 # constant
        end

        # runs with the scaling off
        convection = BettsMillerConvection(spectral_grid; resolution_scaling = false)
        model = PrimitiveWetModel(spectral_grid; convection)
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, steps = 36)
        @test all(isfinite, simulation.variables.prognostic.temperature)
    end

    @testset "Entrainment functors" begin
        for NF in (Float32, Float64)
            ne = NoEntrainment()
            for σ in NF.((0, 0.3, 0.7, 1))
                @test ne(σ) == 0
                @test (@inferred ne(σ)) == 0
            end

            LinearEntrainment(NF)                   # constructor
            le = LinearEntrainment{NF}(; σ_entrainment = 0.5, surface_entrainment = 0.8)
            @test le(NF(1)) ≈ NF(0.8)               # surface: full surface_entrainment
            @test le(NF(0.5)) == 0                  # at σ_entrainment: zero
            @test le(NF(0.2)) == 0                  # above σ_entrainment: zero
            @test le(NF(0.75)) < le(NF(1))          # monotonically non-decreasing in σ
            @test le(NF(0.5)) <= le(NF(0.75)) <= le(NF(1))
            @test (@inferred le(NF(0.8))) isa NF

            ConstantEntrainment(NF)                 # constructor only
            ce = ConstantEntrainment{NF}(; entrainment_rate = 0.3)
            for σ in NF.((0, 0.3, 0.7, 1))
                @test ce(σ) ≈ NF(0.3)
            end
            @test (@inferred ce(NF(0.5))) isa NF

            # mixed fraction over a σ distance, independent of the number of layers, see #1426
            Δσ_ref = ce.reference_layer_thickness
            @test ce(NF(0.5), Δσ_ref) ≈ NF(0.3)             # reference distance: entrainment_rate
            @test ne(NF(0.5), NF(0.1)) == 0
            @test ce(NF(0.5), NF(0)) == 0                   # no distance: no mixing
            @test (@inferred ce(NF(0.5), NF(0.1))) isa NF
            # n thin layers dilute as much as one thick layer
            for n in (2, 8, 100)
                remaining_thin = (1 - ce(NF(0.5), Δσ_ref / n))^n
                @test remaining_thin ≈ 1 - ce(NF(0.5), Δσ_ref)
            end
            @test le(NF(1), Δσ_ref) ≈ NF(0.8)
            @test le(NF(0.4), NF(0.1)) == 0                 # above σ_entrainment: zero
        end
    end

    @testset "Adapt" begin
        # adapt is what moves the model to GPU, NF has to survive it even if no field uses it
        spectral_grid = SpectralGrid(truncation = 15, nlayers = 8)
        for entrainment in (NoEntrainment(), LinearEntrainment(spectral_grid))
            for convection in (
                    BettsMillerConvection(spectral_grid; entrainment),
                    BettsMillerDryConvection(spectral_grid; entrainment),
                )
                adapted = SpeedyWeather.Adapt.adapt(Array, convection)
                @test typeof(adapted) == typeof(convection)
                @test adapted.entrainment == convection.entrainment
            end
        end
    end

    @testset "Entrainment in a model" begin
        spectral_grid = SpectralGrid(truncation = 15, nlayers = 8)
        for entrainment in (NoEntrainment(), LinearEntrainment(spectral_grid), ConstantEntrainment(spectral_grid))
            wet_model = PrimitiveWetModel(spectral_grid; convection = BettsMillerConvection(spectral_grid; entrainment))
            wet_model.feedback.verbose = false
            wet_simulation = initialize!(wet_model)
            run!(wet_simulation, steps = 12)
            @test !any(isnan, wet_simulation.variables.prognostic.temperature)

            dry_model = PrimitiveDryModel(spectral_grid; convection = BettsMillerDryConvection(spectral_grid; entrainment))
            dry_model.feedback.verbose = false
            dry_simulation = initialize!(dry_model)
            run!(dry_simulation, steps = 12)
            @test !any(isnan, dry_simulation.variables.prognostic.temperature)
        end
    end

    @testset "Entrainment has an effect" begin
        # direct, deterministic comparison on the *same* atmospheric snapshot (rather than
        # comparing two independent model runs, which diverge chaotically regardless of
        # entrainment and so cannot isolate its effect)
        spectral_grid = SpectralGrid(truncation = 15, nlayers = 8)
        model = PrimitiveWetModel(spectral_grid)
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, steps = 5)

        vars = simulation.variables
        nlayers = spectral_grid.nlayers
        temp = SpeedyWeather.get_prognostic_step(vars.grid.temperature, model.time_stepping, model.convection)
        humid = SpeedyWeather.get_prognostic_step(vars.grid.humidity, model.time_stepping, model.convection)
        geopotential = vars.dynamics.geopotential
        pₛ = vars.parameterizations.surface_pressure
        σ = model.geometry.σ_levels_full
        RH = model.convection.relative_humidity

        temp_ref_none = similar(vars.scratch.grid.a)
        humid_ref_none = similar(vars.scratch.grid.b)
        temp_ref_ent = similar(vars.scratch.grid.a)
        humid_ref_ent = similar(vars.scratch.grid.b)
        entrainment = ConstantEntrainment(spectral_grid; entrainment_rate = 0.3)

        any_different = false
        deeper_with_entrainment = 0
        for ij in 1:spectral_grid.npoints
            lzb_none = SpeedyWeather.pseudo_adiabat!(
                ij, temp_ref_none, humid_ref_none, temp, humid, geopotential,
                pₛ[ij], σ, model.atmosphere, RH, NoEntrainment(),
            )
            lzb_ent = SpeedyWeather.pseudo_adiabat!(
                ij, temp_ref_ent, humid_ref_ent, temp, humid, geopotential,
                pₛ[ij], σ, model.atmosphere, RH, entrainment,
            )
            # entrainment dilutes the rising parcel with environmental air, which generally
            # reduces its buoyancy, so the LZB with entrainment is usually not above (i.e. not a
            # smaller layer index than) the LZB without entrainment. But T and q are mixed linearly
            # while the virtual temperature T(1+μq) is their product: for a parcel colder but
            # moister than its environment the mixture's Tᵥ can exceed both, so a marginally
            # non-buoyant parcel can become buoyant. Allow such rare columns
            deeper_with_entrainment += lzb_ent < lzb_none
            any_different |= temp_ref_ent[ij, :] != temp_ref_none[ij, :]
        end
        @test deeper_with_entrainment <= spectral_grid.npoints ÷ 100
        @test any_different   # entrainment must actually change the reference profile somewhere
    end

    @testset "Reference profile invariants" begin
        spectral_grid = SpectralGrid(truncation = 15, nlayers = 8)
        model = PrimitiveWetModel(spectral_grid)
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, steps = 5)

        vars = simulation.variables
        nlayers = spectral_grid.nlayers
        temp = SpeedyWeather.get_prognostic_step(vars.grid.temperature, model.time_stepping, model.convection)
        humid = SpeedyWeather.get_prognostic_step(vars.grid.humidity, model.time_stepping, model.convection)
        geopotential = vars.dynamics.geopotential
        pₛ = vars.parameterizations.surface_pressure
        σ = model.geometry.σ_levels_full
        temp_ref_profile = vars.scratch.grid.a
        humid_ref_profile = vars.scratch.grid.b

        for ij in (1, spectral_grid.npoints ÷ 2, spectral_grid.npoints)
            lzb = SpeedyWeather.pseudo_adiabat!(
                ij, temp_ref_profile, humid_ref_profile, temp, humid, geopotential,
                pₛ[ij], σ, model.atmosphere, model.convection.relative_humidity, model.convection.entrainment,
            )
            @test 1 <= lzb <= nlayers
            @test !any(isnan, view(temp_ref_profile, ij, :))
            @test !any(isnan, view(humid_ref_profile, ij, :))
            for k in 1:(lzb - 1)
                @test temp_ref_profile[ij, k] == temp[ij, k]
                @test humid_ref_profile[ij, k] == humid[ij, k]
            end
        end

        temp_ref_profile_dry = vars.scratch.grid.a
        for ij in (1, spectral_grid.npoints ÷ 2, spectral_grid.npoints)
            temp_parcel = temp[ij, nlayers]
            lzb = SpeedyWeather.dry_adiabat!(
                ij, temp_ref_profile_dry, temp, temp_parcel, σ, model.atmosphere, NoEntrainment(),
            )
            @test 1 <= lzb <= nlayers
            @test !any(isnan, view(temp_ref_profile_dry, ij, :))
            for k in 1:(lzb - 1)
                @test temp_ref_profile_dry[ij, k] == temp[ij, k]
            end
        end
    end

    @testset "Convective snow" begin
        spectral_grid = SpectralGrid(truncation = 15, nlayers = 8)
        model = PrimitiveWetModel(spectral_grid)  # snow = true by default
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, steps = 20)   # spin up so some columns actually convect

        vars = simulation.variables
        @test model.convection.snow == true
        @test haskey(vars.output, :snow_convection)
        @test haskey(vars.parameterizations, :snow_rate_convection)
        @test haskey(vars.parameterizations, :snow_rate)

        # two isolated calls of convection! on the *same* atmospheric state (vars.grid is not
        # mutated by convection!), with snow on vs off, so the comparison isn't confounded by
        # chaotic divergence between separate model runs
        convection_snow = model.convection
        convection_no_snow = BettsMillerConvection(spectral_grid; snow = false)

        vars.parameterizations.rain_rate_convection .= 0
        vars.parameterizations.snow_rate_convection .= 0
        SpeedyWeather._column_parameterizations_cpu!(vars, (convection = convection_snow,), model)
        rain_on = copy(vars.parameterizations.rain_rate_convection)
        snow_on = copy(vars.parameterizations.snow_rate_convection)

        vars.parameterizations.rain_rate_convection .= 0
        vars.parameterizations.snow_rate_convection .= 0
        SpeedyWeather._column_parameterizations_cpu!(vars, (convection = convection_no_snow,), model)
        rain_off = copy(vars.parameterizations.rain_rate_convection)
        snow_off = copy(vars.parameterizations.snow_rate_convection)

        @test all(snow_off .== 0)                    # snow = false: never snows
        @test any(snow_on .> 0)                       # some (polar) column does snow by default
        # snow only swaps rain <-> snow after the convective rain is fully computed, so the total
        # is exactly conserved (not merely approximately) between the two configurations
        @test rain_on .+ snow_on == rain_off
    end

    @testset "Column water budget" begin
        # water removed from the column by convection must equal convective precipitation,
        # i.e. rain + snow = -∫ dq/dt dσ ⋅ pₛΔt/(gρ), see #1275
        spectral_grid = SpectralGrid(truncation = 15, nlayers = 8, NF = Float64)
        model = PrimitiveWetModel(spectral_grid)
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, steps = 20)   # spin up so some columns actually convect

        vars = simulation.variables
        humid_tend = SpeedyWeather.get_tendency_step(vars.tendencies.grid.humidity, model.time_stepping, model.convection)
        humid_tend .= 0
        vars.parameterizations.rain_rate_convection .= 0
        vars.parameterizations.snow_rate_convection .= 0
        SpeedyWeather._column_parameterizations_cpu!(vars, (convection = model.convection,), model)

        Δσ = model.geometry.σ_levels_thick
        (; Δt) = model.time_stepping
        g = model.planet.gravity
        ρ = model.atmosphere.water_density
        pₛ = vars.parameterizations.surface_pressure
        precip = Δt * (vars.parameterizations.rain_rate_convection .+ vars.parameterizations.snow_rate_convection)
        @test any(precip .> 0)

        for ij in 1:spectral_grid.npoints
            column_drying = -sum(humid_tend[ij, k] * Δσ[k] for k in eachindex(Δσ)) * pₛ[ij] * Δt / (g * ρ)
            @test precip[ij] ≈ column_drying atol = 1.0e-12
        end
    end
end

@testset "Betts-Miller parcel start" begin
    # convection! for one column with a given parcel start, fresh tendencies and precipitation
    function convect_column!(ij, vars, convection, model)
        temp_tend = SpeedyWeather.get_tendency_step(vars.tendencies.grid.temperature, model.time_stepping, convection)
        humid_tend = SpeedyWeather.get_tendency_step(vars.tendencies.grid.humidity, model.time_stepping, convection)
        temp_tend[ij, :] .= 0
        humid_tend[ij, :] .= 0
        for var in (:rain_rate, :snow_rate, :rain_rate_convection, :snow_rate_convection)
            getproperty(vars.parameterizations, var)[ij] = 0
        end
        vars.parameterizations.cloud_top[ij] = model.spectral_grid.nlayers + 1
        SpeedyWeather.convection!(ij, vars, convection, model)
        return temp_tend[ij, :], humid_tend[ij, :], vars.parameterizations.rain_rate_convection[ij]
    end

    function spun_up(nlayers; NF = Float32)
        spectral_grid = SpectralGrid(truncation = 32; nlayers, NF)
        model = PrimitiveWetModel(spectral_grid)
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, period = Day(1))      # spin up so that columns convect
        return spectral_grid, model, simulation.variables
    end

    @testset "Defaults and Adapt" begin
        spectral_grid = SpectralGrid(truncation = 15, nlayers = 8)
        @test BettsMillerConvection(spectral_grid).parcel isa SurfaceParcel
        for parcel in (SurfaceParcel(), MostUnstableParcel(spectral_grid), MixedLayerParcel(spectral_grid))
            convection = BettsMillerConvection(spectral_grid; parcel)
            adapted = SpeedyWeather.Adapt.adapt(Array, convection)
            @test typeof(adapted) == typeof(convection)
            @test adapted.parcel == parcel
            @test isbits(parcel)
        end
    end

    @testset "Model runs with $(nameof(typeof(parcel)))" for parcel in (
            SurfaceParcel(), MostUnstableParcel(Float32), MixedLayerParcel(Float32),
        )
        spectral_grid = SpectralGrid(truncation = 32, nlayers = 24)
        model = PrimitiveWetModel(spectral_grid; convection = BettsMillerConvection(spectral_grid; parcel))
        model.feedback.verbose = false
        simulation = initialize!(model)
        run!(simulation, steps = 36)
        @test !model.feedback.nans_detected
    end

    spectral_grid, model, vars = spun_up(24)
    (; geometry, atmosphere) = model
    σ = geometry.σ_levels_full
    Δσ = geometry.σ_levels_thick
    nlayers = spectral_grid.nlayers
    temp = SpeedyWeather.get_prognostic_step(vars.grid.temperature, model.time_stepping, model.convection)
    humid = SpeedyWeather.get_prognostic_step(vars.grid.humidity, model.time_stepping, model.convection)
    geopotential = vars.dynamics.geopotential

    @testset "Surface parcel unchanged" begin
        # no layer within the search range: the most unstable parcel is the surface parcel,
        # through the same code path with k₀ = nlayers, so bit-identical tendencies
        surface = BettsMillerConvection(spectral_grid)
        no_search = BettsMillerConvection(spectral_grid; parcel = MostUnstableParcel(spectral_grid; σ_search = 1))
        any_rain = false
        for ij in 1:spectral_grid.npoints
            dT₁, dq₁, rain₁ = convect_column!(ij, vars, surface, model)
            dT₂, dq₂, rain₂ = convect_column!(ij, vars, no_search, model)
            @test dT₁ == dT₂
            @test dq₁ == dq₂
            @test rain₁ == rain₂
            any_rain |= rain₁ > 0
        end
        @test any_rain
    end

    @testset "No adjustment below the start level, $(nameof(typeof(parcel)))" for parcel in (
            MostUnstableParcel(spectral_grid), MixedLayerParcel(spectral_grid),
        )
        convection = BettsMillerConvection(spectral_grid; parcel)
        temp_ref = vars.scratch.grid.a
        humid_ref = vars.scratch.grid.b
        elevated_columns = 0
        for ij in 1:spectral_grid.npoints
            start = SpeedyWeather.parcel_start(parcel, ij, temp, humid, geopotential, σ, Δσ, atmosphere)
            k₀ = start[1]
            @test 1 <= k₀ <= nlayers
            parcel isa MostUnstableParcel && @test (σ[k₀] >= parcel.σ_search) | (k₀ == nlayers)
            parcel isa MixedLayerParcel && @test all(σ[k₀:nlayers] .>= 1 - parcel.depth) | (k₀ == nlayers)
            elevated_columns += k₀ < nlayers

            pₛ = vars.parameterizations.surface_pressure[ij]
            lzb = SpeedyWeather.pseudo_adiabat!(
                ij, temp_ref, humid_ref, temp, humid, geopotential, pₛ, σ, atmosphere,
                convection.relative_humidity, convection.entrainment, start,
            )
            @test lzb <= k₀
            # reference profiles are the environment below the start level and above the LZB
            for k in vcat(1:(lzb - 1), (k₀ + 1):nlayers)
                @test temp_ref[ij, k] == temp[ij, k]
                @test humid_ref[ij, k] == humid[ij, k]
            end
            # and so are the tendencies below the start level
            dT, dq, _ = convect_column!(ij, vars, convection, model)
            @test all(iszero, dT[(k₀ + 1):nlayers])
            @test all(iszero, dq[(k₀ + 1):nlayers])
        end
        @test elevated_columns > 0
    end

    @testset "Elevated convection" begin
        # the rainiest column with a cold and dry lowermost layer: the surface parcel is not buoyant,
        # the most unstable parcel starts above the surface layer and convects
        spectral_grid, model, vars = spun_up(8)
        nlayers = spectral_grid.nlayers
        surface = BettsMillerConvection(spectral_grid)
        most_unstable = BettsMillerConvection(spectral_grid; parcel = MostUnstableParcel(spectral_grid))
        rain = [convect_column!(ij, vars, surface, model)[3] for ij in 1:spectral_grid.npoints]
        ij = argmax(rain)
        @test rain[ij] > 0

        temp = SpeedyWeather.get_prognostic_step(vars.grid.temperature, model.time_stepping, surface)
        humid = SpeedyWeather.get_prognostic_step(vars.grid.humidity, model.time_stepping, surface)
        temp[ij, nlayers] -= 3
        humid[ij, nlayers] *= 0.6

        _, _, rain_surface = convect_column!(ij, vars, surface, model)
        dT, dq, rain_most_unstable = convect_column!(ij, vars, most_unstable, model)
        @test rain_surface == 0
        @test rain_most_unstable > 0
        @test dT[nlayers] == 0
        @test dq[nlayers] == 0
    end
end
