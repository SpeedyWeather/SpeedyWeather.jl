@testset "FullGaussianGrid: Test grid and spectral resolution match" begin

    p = 5:10

    @testset for dealiasing in [2, 3]
        # powers of two, T32, T64, T128, etc (1-based truncation)
        truncations = [2^i for i in p]                  # spectral resolutions
        nlons = [(dealiasing + 1) * 2^i for i in p]     # number of longitudes
        nlats = nlons / 2                               # number of latitudes
        for (truncation, nlon, nlat) in zip(truncations, nlons, nlats)
            nlat_half = SpeedyTransforms.get_nlat_half(truncation, dealiasing)
            @test (nlon, nlat) == (4nlat_half, 2nlat_half)

            truncation2 = SpeedyTransforms.get_truncation(nlat_half, dealiasing)
            @test truncation == truncation2
        end
    end

    # for these resolutions just test idempotence as the roundup_fft may
    # give various other options than just the 3*2^n-matching
    @testset for dealiasing in [2, 3]
        # T43, T86, T171, T342, T683, T1366 etc (1-based truncation = T + 1)
        truncations = [floor(Int, 2^(i + 2) / 3) + 1 for i in p]
        for truncation in truncations
            nlat_half = SpeedyTransforms.get_nlat_half(truncation, dealiasing)
            truncation2 = SpeedyTransforms.get_truncation(nlat_half, dealiasing)
            nlat_half2 = SpeedyTransforms.get_nlat_half(truncation2, dealiasing)
            @test nlat_half == nlat_half2
        end
    end
end

# for the following testsets test some spectral truncations
# but not too large ones as they take so long
spectral_truncations = (32, 64, 128)
spectral_truncations_inexact = (128, 256)

@testset "Transform: l=0, m=0 is constant > 0" begin
    @testset for truncation in spectral_truncations
        @testset for NF in (Float32, Float64)
            @testset for Grid in (
                    FullGaussianGrid,
                    FullClenshawGrid,
                    OctahedralGaussianGrid,
                    OctahedralClenshawGrid,
                    OctaminimalGaussianGrid,
                    HEALPixGrid,
                    OctaHEALPixGrid,
                    FullHEALPixGrid,
                    FullOctaHEALPixGrid,
                )

                spectrum = Spectrum(truncation)
                grid = Grid(SpeedyTransforms.get_nlat_half(truncation))
                S = SpectralTransform(spectrum, grid; NF)

                alms = zeros(LowerTriangularMatrix{Complex{NF}}, spectrum)
                fill!(alms, 0)
                alms[1, 1] = 1

                map = transform(alms, S)

                for ij in eachgridpoint(map)
                    @test map[ij] ≈ map[1] > zero(NF)
                end
            end
        end
    end
end

@testset "Transform: Individual Legendre polynomials" begin
    @testset for truncation in spectral_truncations
        @testset for NF in (Float32, Float64)
            @testset for Grid in (
                    FullGaussianGrid,
                    FullClenshawGrid,
                    OctahedralGaussianGrid,
                    OctahedralClenshawGrid,
                )

                spectrum = Spectrum(truncation)
                grid = Grid(SpeedyTransforms.get_nlat_half(truncation))
                S = SpectralTransform(spectrum, grid; NF)

                lmax = 3
                for l in 1:lmax
                    for m in 1:l
                        alms = zeros(LowerTriangularMatrix{Complex{NF}}, spectrum)
                        alms[l, m] = 1

                        map = transform(alms, S)
                        alms2 = transform(map, S)

                        for lm in eachindex(alms, alms2)
                            @test alms[lm] ≈ alms2[lm] atol = 100 * eps(NF)
                        end
                    end
                end
            end
        end
    end
end

@testset "Transform: Singleton dimensions" begin
    @testset for truncation in spectral_truncations
        @testset for NF in (Float32, Float64)
            @testset for Grid in (
                    FullGaussianGrid,
                    FullClenshawGrid,
                    OctahedralGaussianGrid,
                    OctahedralClenshawGrid,
                    OctaminimalGaussianGrid,
                )

                spectrum = Spectrum(truncation)
                grid = Grid(SpeedyTransforms.get_nlat_half(truncation))
                S = SpectralTransform(spectrum, grid; NF)

                lmax = 3
                for l in 1:lmax
                    for m in 1:l
                        alms = zeros(LowerTriangularMatrix{Complex{NF}}, spectrum)
                        alms[l, m] = 1

                        map = transform(alms, S)

                        # add singleton dimension for lower triangular matrix
                        alms2 = zeros(Complex{NF}, spectrum, 1)
                        alms2[:, 1] = alms
                        map2 = deepcopy(map)
                        transform!(map2, alms2, S)

                        for ij in eachindex(map, map2)
                            @test map[ij] == map2[ij]
                        end

                        # add singleton dimension for grid
                        field = randn(NF, grid)
                        alms = transform(field, S)
                        alms2 = deepcopy(alms)

                        field3D = zeros(NF, grid, 1)
                        field3D[:, 1] = field       # without broadcasting
                        field3D[:, 1] .= field      # with

                        transform!(alms2, field3D, S)

                        for lm in eachindex(alms, alms2)
                            @test alms[lm] == alms2[lm]
                        end
                    end
                end
            end
        end
    end
end

@testset "Transform: Real to real transform" begin
    for NF in (Float32, Float64)
        # test Float64 -> Float32
        spectrum = Spectrum(31)
        grid = OctahedralGaussianGrid(24)
        S = SpectralTransform(spectrum, grid; NF)

        # create real and complex otherwise identical
        Lreal = randn(LowerTriangularMatrix{NF}, spectrum)
        Lcomplex = complex.(Lreal)

        field1 = zeros(Float64, grid)
        field2 = zeros(Float64, grid)

        S = SpectralTransform(spectrum, grid; NF)

        transform!(field1, Lreal, S)
        transform!(field2, Lcomplex, S)

        for ij in eachindex(field1, field2)
            @test field1[ij] ≈ field2[ij]
        end
    end
end

@testset "Transform: NF flexibility spectral inputs" begin

    # test Float64 -> Float32
    spectrum = Spectrum(31)
    L_f32 = randn(ComplexF32, spectrum)
    L_f64 = ComplexF64.(L_f32)

    grid = OctahedralGaussianGrid(24)
    field1 = zeros(Float32, grid)
    field2 = zeros(Float32, grid)

    S = SpectralTransform(spectrum, grid, NF = Float32)

    transform!(field1, L_f64, S)    # Float64 -> Float32
    transform!(field2, L_f32, S)    # Float32 -> Float32

    for ij in eachindex(field1, field2)
        @test field1[ij] ≈ field2[ij] atol = sqrt(eps(Float32))
    end

    # TODO NF flexibility for grid inputs currently not supported for a good reason:
    # the fourier transform is pre-planned for number type NF so you can't use another one
    # above in spectral->grid this doesn't matter as the fourier transform is applied after
    # the Legendre transform (which isn't pre-planned and hence NF flexible)
    # consequently, the following is commented out

    # L1 = deepcopy(L_f32)
    # L2 = deepcopy(L_f32)
    # fill!(L1, 0)
    # fill!(L2, 0)

    # field3_f32 = randn(grid)
    # field3_f64 = Float64.(field3_f32)

    # transform!(L1, field3_f32, S)
    # transform!(L2, field3_f64, S)    # throws an error
end

@testset "Transform: allocating transform returns number format of S" begin
    # the Fourier transform is pre-planned for the number format of S, so the allocating
    # transform converts to it, that way a roundtrip also works with other input number formats
    spectrum = Spectrum(31)
    grid = OctahedralGaussianGrid(24)
    S = SpectralTransform(spectrum, grid, NF = Float32)

    L_f64 = randn(ComplexF64, spectrum)
    field = transform(L_f64, S)     # Float64 -> Float32
    @test eltype(field) == Float32

    L = transform(field, S)         # Float32 -> Float32
    @test eltype(L) == ComplexF32
end

@testset "Transform: NF flexibility for spectral outputs" begin

    # test Float32 -> Float64
    spectrum = Spectrum(31)
    grid = OctahedralGaussianGrid(24)
    field = randn(Float32, grid)

    L1 = zeros(Complex{Float32}, spectrum)
    L2 = zeros(Complex{Float64}, spectrum)

    S = SpectralTransform(spectrum, grid)

    transform!(L1, field, S)  # Float32 -> Float32
    transform!(L2, field, S)  # Float32 -> Float64

    for lm in eachindex(L1, L2)
        @test L1[lm] ≈ L2[lm]
    end

    # TODO similar to the above, NF flexibility for field outputs currently not supported because
    # the fourier transform is pre-planned and inplace with LinearAlgebra.mul! which cannot write into
    # another eltype than the FFT plan
end

@testset "Transform: Individual Legendre polynomials (inexact transforms)" begin
    @testset for truncation in spectral_truncations_inexact
        @testset for NF in (Float32, Float64)
            @testset for Grid in (
                    HEALPixGrid,
                    OctaHEALPixGrid,
                    OctaminimalGaussianGrid,
                    FullHEALPixGrid,
                    FullOctaHEALPixGrid,
                )

                spectrum = Spectrum(truncation)
                grid = Grid(SpeedyTransforms.get_nlat_half(truncation))
                S = SpectralTransform(spectrum, grid; NF)

                lmax = 3
                for l in 1:lmax
                    for m in 1:l
                        alms = zeros(Complex{NF}, spectrum)
                        alms[l, m] = 1

                        map = transform(alms, S)
                        alms2 = transform(map, S)

                        tol = 1.0e-3

                        for lm in eachindex(alms, alms2)
                            @test alms[lm] ≈ alms2[lm] atol = tol rtol = tol
                        end
                    end
                end
            end
        end
    end
end

@testset "Transform: Orography (exact grids)" begin

    # Test for variable resolution
    @testset for truncation in [32, 43]
        @testset for NF in (Float64, Float32)
            @testset for Grid in (
                    FullGaussianGrid,
                    FullClenshawGrid,
                    OctahedralGaussianGrid,
                    OctahedralClenshawGrid,
                )

                # clenshaw-curtis grids are only exact for cubic truncation
                dealiasing = Grid in (FullGaussianGrid, OctahedralGaussianGrid) ? 2 : 3

                spectrum = Spectrum(truncation)
                grid = Grid(SpeedyTransforms.get_nlat_half(truncation, dealiasing))
                S = SpectralTransform(spectrum, grid; NF)

                # field that could be orography
                orography_rough = 5000 * rand(NF, grid) .^ 2
                oro_spec = transform(orography_rough, S)

                # spectral smoothing
                t = round(Int, truncation * 0.95)
                oro_spec = SpeedyTransforms.spectral_smoothing(oro_spec, 0.1, power = 1, truncation = t)

                oro_grid1 = transform(oro_spec, S)
                oro_spec1 = transform(oro_grid1, S)
                oro_grid2 = transform(oro_spec1, S)
                oro_spec2 = transform(oro_grid2, S)

                tol = NF == Float32 ? 2 * sqrt(eps(NF)) : 5.0e-7

                for lm in eachindex(oro_spec1, oro_spec2)
                    @test oro_spec1[lm] ≈ oro_spec2[lm] atol = tol rtol = tol
                end
                for ij in eachindex(oro_grid1, oro_grid2)
                    @test oro_grid1[ij] ≈ oro_grid2[ij] atol = tol rtol = tol
                end
            end
        end
    end
end

@testset "Transform roundtrip accuracy" begin
    # only Gaussian transforms are exact, that's why we need have different tolerenaces
    # the tolerances below were just emperically found and are kept to ensure
    # we don't introduce bugs

    tolerances = [
        1.0e-13,    # FullGaussianGrid
        1.0e-12,    # FullClenshawGrid
        1.0e-13,    # OctahedralGaussianGrid
        1.0e-12,    # OctahedralClenshawGrid
        5.0e-4,     # OctaminimalGaussianGrid
        1.0e-2,     # HEALPixGrid
        1.0e-2,     # OctaHEALPixGrid
    ]
    @testset for truncation in [43, 64]
        @testset for (i_grid, Grid) in enumerate(
                (
                    FullGaussianGrid,
                    FullClenshawGrid,
                    OctahedralGaussianGrid,
                    OctahedralClenshawGrid,
                    OctaminimalGaussianGrid,
                    HEALPixGrid,
                    OctaHEALPixGrid,
                )
            )

            # TODO: other dealising for other grids?
            dealiasing = 3
            NF = Float64
            nlayers = 8

            spectrum = Spectrum(truncation)
            grid = Grid(SpeedyTransforms.get_nlat_half(truncation, dealiasing))
            S = SpectralTransform(spectrum, grid; NF, nlayers)

            # start in spectral space but compare in grid space to
            # avoid inaccuracies due to filtering out higher frequencies
            spec = randn(Complex{NF}, spectrum, nlayers)
            grid = transform(spec, S)

            spec_roundtrip = transform(grid, S)
            grid_roundtrip = transform(spec_roundtrip, S)

            @test grid_roundtrip ≈ grid rtol = tolerances[i_grid]
        end
    end
end

@testset "Transform: per-K FFT plan multiplexing" begin
    # FFTW/cuFFT plans bake the batch dim K into the plan. SpectralTransform pre-plans for each
    # K in `transform_batch`; the K=1 entry is the serial fallback. This test verifies:
    #   (a) the plan dict has the expected K keys,
    #   (b) batched calls at each planned K give a faithful spec→grid→spec→grid roundtrip,
    #   (c) unplanned K still works (falls back to serial via `_fourier!` dispatch).
    NF = Float64
    truncation = 32
    dealiasing = 3
    nlayers = 4
    spectrum = Spectrum(truncation)
    grid = FullGaussianGrid(SpeedyTransforms.get_nlat_half(truncation, dealiasing))

    S = SpectralTransform(spectrum, grid; NF, nlayers, transform_batch = Int[1, 2, 4])

    # (a) planned plans present, scratch sized to max planned K. K=1 lives in the always-built serial
    # plan vector; the batched (K>1) plans are keyed by K in the batched Dicts.
    @test length(S.rfft_plan_serial) == S.grid.nlat_half
    @test length(S.brfft_plan_serial) == S.grid.nlat_half
    @test sort!(collect(keys(S.rfft_plans_batched))) == [2, 4]
    @test sort!(collect(keys(S.brfft_plans_batched))) == [2, 4]
    @test S.nlayers == 4

    # (c) on CPU `ensure_batched_plans!` is a pure lookup — K=1 and unplanned K stay on the
    # serial/chunked path and no plans are created on the fly (that is GPU-only, where the serial
    # path is neither batched nor GPU-graph captured).
    @test SpeedyTransforms.ensure_batched_plans!(S, 1) == false
    @test SpeedyTransforms.ensure_batched_plans!(S, 3) == false
    @test SpeedyTransforms.ensure_batched_plans!(S, 2) == true
    @test sort!(collect(keys(S.rfft_plans_batched))) == [2, 4]

    # (b)+(c) roundtrip at each K — including K=3 which is NOT in the planned set
    # and must therefore go through the K=1 serial fallback via `_fourier!` dispatch.
    for K in (1, 2, 3, 4)
        spec_in = randn(Complex{NF}, spectrum, K)
        grid_out = transform(spec_in, S)
        spec_back = transform(grid_out, S)
        grid_back = transform(spec_back, S)
        @test grid_back ≈ grid_out rtol = 1.0e-13
    end
end

@testset "Fourier transform as truncated DFT: defaults" begin
    # FFTs by default on the CPU: no DFT matrices and no bands of rings. The truncated DFT is the default on
    # Reactant (tested in SpeedyWeather/test/reactant) and on the GPU backends whose extension says so
    # (SpeedyWeather/test/GPU)
    spectrum = Spectrum(truncation = 32)
    S = SpectralTransform(spectrum)
    @test SpeedyTransforms.default_dft_bands(SpeedyTransforms.CPU(), spectrum, S.grid) == 0
    @test isnothing(S.dft_bands)
    @test length(S.fourier_matrix_forward) == length(S.fourier_matrix_inverse) == 0
    @test !occursin("truncated DFT", sprint(show, S))
    @test_throws ArgumentError SpectralTransform(spectrum; dft_bands = -1)

    # the zonal-mean shift of the truncated DFT (`dft_shift`) is on by default, stored, and unused with FFTs
    @test S.dft_shift
    S_shift = SpectralTransform(spectrum; dft_shift = false)
    @test !S_shift.dft_shift
    field = rand(Float32, S.grid)
    @test transform(field, S_shift) == transform(field, S)

    # the number of bands that is used by default grows with the truncation
    (; DEFAULT_BANDS, DEFAULT_BANDS_ABOVE, default_bands) = SpeedyTransforms
    @test default_bands(spectrum) == 1
    for (truncation, bands) in DEFAULT_BANDS
        @test default_bands(Spectrum(; truncation)) == bands
    end
    @test default_bands(Spectrum(truncation = last(DEFAULT_BANDS).first + 1)) == DEFAULT_BANDS_ABOVE

    # the GPU backends use these numbers of bands by default up to a truncation, FFTs above (the methods of
    # `default_dft_bands` for them are in their extensions, tested in SpeedyWeather/test/GPU)
    (; gpu_dft_bands, GPU_DFT_BANDS_MAX_TRUNCATION) = SpeedyTransforms
    @test gpu_dft_bands(spectrum, S.grid) == default_bands(spectrum) == 1
    highest = Spectrum(truncation = GPU_DFT_BANDS_MAX_TRUNCATION)
    @test gpu_dft_bands(highest, S.grid) == default_bands(highest) > 1
    @test gpu_dft_bands(Spectrum(truncation = GPU_DFT_BANDS_MAX_TRUNCATION + 1), S.grid) == 0
end

# The Fourier transform as truncated DFT in bands of consecutive latitude rings, one batched matrix product
# per band and direction in place of the FFTs of the rings (fourier_bands.jl), with the four-point symmetry of
# the rings. The bands and their matrices are shared by all architectures, the kernels around the products run
# on the CPU here; on GPUs they are tested in SpeedyWeather/test/GPU, the traced array operations of Reactant
# in SpeedyWeather/test/reactant.
@testset "Fourier transform as truncated DFT in bands of rings" begin
    truncation = 21
    spectrum = Spectrum(; truncation)
    (; ring_bands) = SpeedyTransforms

    @testset "Structure of the bands, $Grid" for Grid in (OctahedralGaussianGrid, HEALPixGrid, FullGaussianGrid)
        grid = Grid(SpeedyTransforms.get_nlat_half(truncation, SpeedyTransforms.default_dealiasing(Grid)))
        (; nlat_half) = grid
        nlayers = 2
        S = SpectralTransform(spectrum, grid; dft_bands = 4, nlayers)
        (; bands, matrices, workspace) = S.dft_bands
        (; quads, orders, quad_rows, order_rows, rotation, ring_layout) = workspace
        @test SpeedyTransforms.has_symmetric_rings(grid)
        norders = min.(S.mmax_truncation .+ 1, S.nlons .÷ 2 .+ 1)       # orders the Legendre transform keeps
        @test norders == SpeedyTransforms.ring_orders(S.nlons, S.mmax_truncation)

        # every ring once, each band padded to its longest ring and its highest order
        @test reduce(vcat, [collect(band.rings) for band in bands]) == 1:nlat_half
        @test all(band -> band.npairs == maximum(S.nlons[band.rings]) ÷ 2, bands)
        @test all(band -> band.N_orders == maximum(norders[band.rings]), bands)
        # per band the orders of a parity times the quads of points of its longest ring, for all its rings
        # and the four parts of the symmetry
        matrix_sizes = [SpeedyTransforms.band_matrix_size(band) for band in bands]
        @test matrix_sizes == [(cld(band.N_orders, 2), band.npairs ÷ 2, 4length(band.rings)) for band in bands]
        # one matrix per ring, or one for all rings of a band that have the same points and orders: all rings
        # of a full grid
        alike = [allequal(S.nlons[band.rings]) && allequal(norders[band.rings]) for band in bands]
        nmatrices = [length(W) ÷ (nrows * nquads * 4) for (W, (nrows, nquads, _)) in zip(matrices, matrix_sizes)]
        @test nmatrices == [alike[b] ? 1 : length(bands[b].rings) for b in eachindex(bands)]
        Grid == FullGaussianGrid && @test nmatrices == [1]
        Grid == OctahedralGaussianGrid && @test nmatrices == length.(getfield.(bands, :rings))
        @test SpeedyTransforms.shares_ring_matrices(S.architecture)
        # cosines and sines of the angles of the quads from the axis of symmetry of a ring, the even and the
        # odd orders apart, zero beyond its quads and orders: on the first ring of the last band
        band = last(bands)
        nrows, nquads, _ = last(matrix_sizes)
        W = reshape(last(matrices), nrows, nquads, last(nmatrices), 4)
        j = first(band.rings)
        n = S.nlons[j]
        even, odd = 0:2:(norders[j] - 1), 1:2:(norders[j] - 1)          # orders, 0-based
        @test W[eachindex(even), 1:(n ÷ 4), 1, 1] ≈ [cospi(m * (2q - n - 1) / n) for m in even, q in 1:(n ÷ 4)]
        @test W[eachindex(odd), 1:(n ÷ 4), 1, 2] ≈ [cospi(m * (2q - n - 1) / n) for m in odd, q in 1:(n ÷ 4)]
        @test W[eachindex(even), 1:(n ÷ 4), 1, 3] ≈ [sinpi(m * (2q - n - 1) / n) for m in even, q in 1:(n ÷ 4)]
        @test W[eachindex(odd), 1:(n ÷ 4), 1, 4] ≈ [sinpi(m * (2q - n - 1) / n) for m in odd, q in 1:(n ÷ 4)]
        @test all(iszero, W[(length(even) + 1):end, :, 1, [1, 3]]) && all(iszero, W[(length(odd) + 1):end, :, 1, [2, 4]])
        @test all(iszero, W[:, (n ÷ 4 + 1):end, 1, :])
        # consecutive bands of the same size are merged: one band for a full grid
        Grid == OctahedralGaussianGrid && @test length(bands) == 4
        Grid == FullGaussianGrid && @test length(bands) == 1
        @test length(bands) <= 4

        # one row of the index tables per quad of points and per order of a ring, the rest is padding
        @test size(quad_rows, 1) == sum(nquads * length(band.rings) for ((_, nquads, _), band) in zip(matrix_sizes, bands))
        @test size(order_rows, 1) == length(rotation) == sum(2nrows * length(band.rings) for ((nrows, _, _), band) in zip(matrix_sizes, bands))
        @test count(row -> 4row[2] <= S.nlons[row[1]], eachrow(quad_rows)) == sum(S.nlons) ÷ 4
        @test count(row -> row[2] <= norders[row[1]], eachrow(order_rows)) == sum(norders)
        @test all(abs.(rotation) .≈ [row[2] <= norders[row[1]] for row in eachrow(order_rows)])
        # the ring on the Equator of an odd number of rings is its own southern ring
        @test (ring_layout[nlat_half, 4] == -1) == isodd(S.nlat)
        @test all(>=(0), ring_layout[1:(nlat_half - 1), 4])
        # scratch memory of the products for the northern and southern rings of all layers
        @test workspace.nlayers == nlayers
        @test length(quads) == 2nlayers * 4size(quad_rows, 1)
        @test length(orders) == 2nlayers * 2size(order_rows, 1)

        n = length(bands)
        @test occursin("truncated DFT in $n band$(n == 1 ? "" : "s") of rings", sprint(show, S))
        # more bands than rings: one ring per band (where the rings differ)
        @test length(SpectralTransform(spectrum, grid; dft_bands = 1000).dft_bands.bands) <= nlat_half
    end

    # the bands of rings as Reactant has them (all orders of a ring up to its Nyquist frequency, at most mmax)
    @test ring_bands([4, 8, 12, 16], 5, 2) == [(rings = 1:2, npairs = 4, N_orders = 5), (rings = 3:4, npairs = 8, N_orders = 5)]
    @test ring_bands([4, 8, 12, 16], [1, 2, 2, 3], 4) == [
        (rings = 1:1, npairs = 2, N_orders = 1), (rings = 2:2, npairs = 4, N_orders = 2),
        (rings = 3:3, npairs = 6, N_orders = 2), (rings = 4:4, npairs = 8, N_orders = 3),
    ]
    @test ring_bands(fill(8, 6), 4, 3) == [(rings = 1:6, npairs = 4, N_orders = 4)]

    # the rotation of an order to the axis of symmetry of a ring from its first point
    @test SpeedyTransforms.ring_rotation(0, 8) == 1
    @test SpeedyTransforms.ring_rotation(3, 8) ≈ cispi(-3 * 7 / 8)
    @test SpeedyTransforms.ring_rotation(4, 8) == im            # exp(-3.5πi), exact for the Nyquist order

    # the four-point symmetry needs a multiple of four longitudes on every ring
    for nlons in ([3, 5], [6, 10])
        rings = [range(1 + sum(nlons[1:(j - 1)]); length = nlons[j]) for j in eachindex(nlons)]
        @test_throws ArgumentError SpeedyTransforms.fourier_band_matrices(
            SpeedyTransforms.CPU(), Float32, 1, nlons, [1, 2]; nlayers = 1, rings = [rings; rings], nlat = 4,
        )
    end
    @test SpeedyTransforms.has_symmetric_rings(FullGaussianGrid(4))

    # the same as with FFTs: the Fourier stage on the orders the Legendre transform reads, and the whole
    # transform; also on grids with a ring on the Equator (HEALPix, Clenshaw-Curtis) and for fewer layers
    # than the transform was created for
    @testset "Against the FFTs, $Grid, $NF" for (Grid, NF) in (
            (FullGaussianGrid, Float64), (OctahedralGaussianGrid, Float32), (OctahedralGaussianGrid, Float64),
            (HEALPixGrid, Float64), (OctaHEALPixGrid, Float64), (OctahedralClenshawGrid, Float64),
        )
        grid = Grid(SpeedyTransforms.get_nlat_half(truncation, SpeedyTransforms.default_dealiasing(Grid)))
        nlayers = 3
        rtol = 100 * eps(NF)
        # the reference: FFTs and the Legendre transform without bands, whatever the defaults are
        S_reference = SpectralTransform(spectrum, grid; NF, nlayers, dft_bands = 0, legendre_bands = 0)
        @test isnothing(S_reference.dft_bands) && isnothing(S_reference.legendre_bands)

        for (dft_bands, legendre_bands) in ((1, 0), (3, 2), (1000, 0))
            S = SpectralTransform(spectrum, grid; NF, nlayers, dft_bands, legendre_bands)
            (; quads, orders) = S.dft_bands.workspace

            for K in (nlayers, nlayers - 1)
                coeffs = rand(Complex{NF}, spectrum, K)
                # scratch memory of the products that is read before it is written would show up as NaN
                fill!(quads, NaN), fill!(orders, NaN)
                @test transform(coeffs, S) ≈ transform(coeffs, S_reference) rtol = rtol
                field = rand(NF, grid, K)
                fill!(quads, NaN), fill!(orders, NaN)
                @test transform(field, S) ≈ transform(field, S_reference) rtol = rtol
            end

            # a single layer as vectors
            coeffs, field = rand(Complex{NF}, spectrum), rand(NF, grid)
            @test transform(coeffs, S) ≈ transform(coeffs, S_reference) rtol = rtol
            @test transform(field, S) ≈ transform(field, S_reference) rtol = rtol

            # more layers than the scratch memory of the transform has: in chunks, as with FFTs
            coeffs, field = rand(Complex{NF}, spectrum, 2nlayers + 1), rand(NF, grid, 2nlayers + 1)
            @test transform(coeffs, S) ≈ transform(coeffs, S_reference) rtol = rtol
            @test transform(field, S) ≈ transform(field, S_reference) rtol = rtol
        end

        # the Fourier stage alone
        S = SpectralTransform(spectrum, grid; NF, nlayers, dft_bands = 3)
        norders = min.(S.mmax_truncation .+ 1, S.nlons .÷ 2 .+ 1)
        (; north, south) = S.scratch_memory
        north_reference, south_reference = S_reference.scratch_memory.north, S_reference.scratch_memory.south
        kept = [m <= norders[j] for m in axes(north, 1), k in 1:1, j in axes(north, 3)]

        field = rand(NF, grid, nlayers)
        fill!(north, 0), fill!(south, 0)
        @test SpeedyTransforms.fourier_in_bands(S, nlayers)
        @test !SpeedyTransforms.fourier_in_bands(S, nlayers + 1)
        @test !SpeedyTransforms.fourier_in_bands(S_reference, nlayers)
        SpeedyTransforms._fourier!(north, south, field, S)
        SpeedyTransforms._fourier!(north_reference, south_reference, field, S_reference)
        @test north ≈ kept .* north_reference rtol = rtol       # only the orders the Legendre transform reads
        @test south ≈ kept .* south_reference rtol = rtol

        # spectral to grid, also accumulating onto the field, as the adjoint of the transform does
        north .= north_reference .= kept .* rand(Complex{NF}, size(north))
        south .= south_reference .= kept .* rand(Complex{NF}, size(south))
        field, field_reference = (zeros(NF, grid, nlayers) for _ in 1:2)
        SpeedyTransforms._fourier!(field, north, south, S)
        SpeedyTransforms._fourier!(field_reference, north_reference, south_reference, S_reference)
        @test field ≈ field_reference rtol = rtol
        SpeedyTransforms._fourier!(field, north, south, S; add = true)
        @test field ≈ 2field_reference rtol = rtol

        # a ring closer to the Equator can have fewer orders than one closer to the pole (the shortcuts that
        # depend on the cosine of latitude): the matrix of a band is zero where a ring doesn't have an order
        if Grid == HEALPixGrid
            LegendreShortcut = SpeedyTransforms.LegendreShortcutLinCubCoslat
            S_shortcut_reference = SpectralTransform(spectrum, grid; NF, nlayers, LegendreShortcut, dft_bands = 0, legendre_bands = 0)
            S_shortcut = SpectralTransform(spectrum, grid; NF, nlayers, LegendreShortcut, dft_bands = 3)
            @test !issorted(S_shortcut.mmax_truncation)
            coeffs, field = rand(Complex{NF}, spectrum, nlayers), rand(NF, grid, nlayers)
            @test transform(coeffs, S_shortcut) ≈ transform(coeffs, S_shortcut_reference) rtol = rtol
            @test transform(field, S_shortcut) ≈ transform(field, S_shortcut_reference) rtol = rtol
        end
    end

    # the zonal-mean shift (`dft_shift`): a quarter of the sum of the first quad of a ring off all its points
    # before the products, and the sum times the number of quads back onto the order m = 0 after them; also
    # on grids with a ring on the Equator, which is transformed once
    @testset "Zonal-mean shift, $Grid, $NF" for (Grid, NF) in (
            (OctahedralGaussianGrid, Float32), (FullGaussianGrid, Float64), (HEALPixGrid, Float32),
            (OctahedralClenshawGrid, Float64),
        )
        grid = Grid(SpeedyTransforms.get_nlat_half(truncation, SpeedyTransforms.default_dealiasing(Grid)))
        nlayers = 3
        rtol = 100 * eps(NF)
        S_reference = SpectralTransform(spectrum, grid; NF, nlayers, dft_bands = 0, legendre_bands = 0, dft_shift=true)
        S_unshifted = SpectralTransform(spectrum, grid; NF, nlayers, dft_bands = 3, dft_shift = false)
        S = SpectralTransform(spectrum, grid; NF, nlayers, dft_bands = 3)       # with the shift by default
        @test S.dft_shift && !S_unshifted.dft_shift
        @test occursin("zonal-mean shift", sprint(show, S))
        @test !occursin("zonal-mean shift", sprint(show, S_unshifted))
        @test SpeedyTransforms.dft_shift_weight.(S.nlons) == S.nlons .÷ 4

        # the same transform as with FFTs, of fields far from zero too, for fewer layers than the transform
        # was created for and for more (in chunks); from spectral to grid there is no shift
        for K in (nlayers, nlayers - 1, 2nlayers + 1)
            field = 250 .+ rand(NF, grid, K)
            @test transform(field, S) ≈ transform(field, S_reference) rtol = rtol
            coeffs = rand(Complex{NF}, spectrum, K)
            @test transform(coeffs, S) == transform(coeffs, S_unshifted)
        end
        field = rand(NF, grid)
        @test transform(field, S) ≈ transform(field, S_reference) rtol = rtol

        # a field that is constant along every ring is zero after the shift: the Fourier stage is exactly zero
        # in the orders m > 0 and exactly the number of points times the constant in m = 0
        rings = RingGrids.eachring(grid)
        latd = RingGrids.get_latd(grid)
        zonal = zeros(NF, grid, nlayers)
        for (j, ring) in enumerate(rings), k in 1:nlayers
            zonal.data[ring, k] .= 250 + 30 * cosd(latd[j]) + k
        end
        norders = SpeedyTransforms.ring_orders(S.nlons, S.mmax_truncation)
        (; north, south) = S.scratch_memory
        SpeedyTransforms._fourier!(north, south, zonal, S)
        nlat = length(rings)
        for j in 1:grid.nlat_half, k in 1:nlayers
            j_south = nlat - j + 1
            @test north[1, k, j] == S.nlons[j] * zonal.data[first(rings[j]), k]
            @test all(iszero, north[2:norders[j], k, j])
            # the ring on the Equator has no southern copy
            @test south[1, k, j] == (j == j_south ? 0 : S.nlons[j] * zonal.data[first(rings[j_south]), k])
            @test all(iszero, south[2:norders[j], k, j])
        end
        zonal_coeffs = transform(zonal, S)
        (; lmax) = spectrum
        @test all(iszero, zonal_coeffs.data[(lmax + 1):end, :])
        @test zonal_coeffs ≈ transform(zonal, S_reference) rtol = rtol

        # the sum of a ring of values around 250, as of a temperature: its rounding error is that of the
        # multiplication and the addition of the shift, and of adding up the small remainders
        if NF == Float32
            londs, _ = RingGrids.get_londlatds(grid)
            wavy = zeros(NF, grid, nlayers)
            for k in 1:nlayers
                wavy.data[:, k] .= 250 .+ 10 .* sind.(3 .* londs) .+ 5 .* cosd.(7 .* londs .+ 20k)
            end
            SpeedyTransforms._fourier!(north, south, wavy, S)
            for j in 1:grid.nlat_half, k in 1:nlayers
                ring_sum = sum(Float64, view(wavy.data, rings[j], k))
                @test abs(real(north[1, k, j]) - ring_sum) <= 2 * eps(NF) * abs(ring_sum)
            end
        end
    end
end

# The Legendre transform in bands of consecutive orders, one batched matrix product per band and direction
# (legendre_bands.jl). The bands, their matrices and index maps are shared by all architectures, the kernels
# around the products run on the CPU here; on GPUs they are tested in SpeedyWeather/test/GPU, the traced
# array operations of Reactant in SpeedyWeather/test/reactant.
@testset "Legendre transform in bands of orders" begin
    truncation = 21
    spectrum = Spectrum(; truncation)
    (; lmax, mmax) = spectrum
    nharmonics = LowerTriangularArrays.nonzeros(spectrum)

    # no bands by default on the CPU
    @test SpeedyTransforms.default_legendre_bands(SpeedyTransforms.CPU(), spectrum) == 0
    @test isnothing(SpectralTransform(spectrum).legendre_bands)
    @test_throws ArgumentError SpectralTransform(spectrum; legendre_bands = -1)

    @testset "Structure of the bands, $Grid" for Grid in (OctahedralGaussianGrid, HEALPixGrid)
        grid = Grid(SpeedyTransforms.get_nlat_half(truncation, SpeedyTransforms.default_dealiasing(Grid)))
        (; nlat_half) = grid
        nlayers = 2
        S = SpectralTransform(spectrum, grid; legendre_bands = 4, nlayers)
        (; bands, polynomials, workspace) = S.legendre_bands
        @test length(bands) == 4
        @test reduce(vcat, [collect(band.orders) for band in bands]) == 1:mmax         # every order once
        # only the degrees l >= m of the lowest order of a band (per parity), the rings from the first that has it
        @test all(band -> band.ndegrees == (lmax - first(band.orders) + 2) ÷ 2, bands)
        @test all(band -> band.rings == findfirst(>=(first(band.orders) - 1), S.mmax_truncation):nlat_half, bands)
        @test [length(P) for P in polynomials] == [length(band.rings) * band.ndegrees * length(band.orders) * 2 for band in bands]

        # every harmonic once in the operands of the bands, the rest is padding
        harmonics = workspace.operand_rows[:, 1]
        @test sort(filter(>(0), harmonics)) == 1:nharmonics
        @test length(harmonics) == sum(band -> 2 * band.ndegrees * length(band.orders), bands)
        # scratch memory of the products for the real and imaginary parts of all layers
        @test length(workspace.operands) == 2nlayers * length(harmonics)
        @test length(workspace.results) == 2nlayers * sum(band -> 2 * length(band.rings) * length(band.orders), bands)

        # the polynomials are only kept in the matrices of the bands
        @test size(S.legendre_polynomials.data, 2) == 0
        @test occursin("in 4 bands of orders", sprint(show, S))

        # more bands than orders: one order per band
        @test length(SpectralTransform(spectrum, grid; legendre_bands = 1000).legendre_bands.bands) == mmax
    end

    # the same transform as without bands, also on a grid with a ring on the Equator (HEALPix) and for
    # fewer layers than the transform was created for
    @testset "Against the transform without bands, $Grid, $NF" for (Grid, NF) in
        ((FullGaussianGrid, Float64), (OctahedralGaussianGrid, Float32), (OctahedralGaussianGrid, Float64), (HEALPixGrid, Float64))
        grid = Grid(SpeedyTransforms.get_nlat_half(truncation, SpeedyTransforms.default_dealiasing(Grid)))
        nlayers = 3
        rtol = 100 * eps(NF)
        # the reference: FFTs and the Legendre transform without bands, whatever the defaults are
        S_reference = SpectralTransform(spectrum, grid; NF, nlayers, dft_bands = 0, legendre_bands = 0)

        for legendre_bands in (1, 3, 1000)
            S = SpectralTransform(spectrum, grid; NF, nlayers, legendre_bands)
            (; operands, results) = S.legendre_bands.workspace

            for K in (nlayers, nlayers - 1)
                coeffs = rand(Complex{NF}, spectrum, K)
                for unscale_coslat in (false, true)
                    # scratch memory of the products that is read before it is written would show up as NaN
                    fill!(operands, NaN), fill!(results, NaN)
                    @test transform(coeffs, S; unscale_coslat) ≈ transform(coeffs, S_reference; unscale_coslat) rtol = rtol
                end
                field = rand(NF, grid, K)
                fill!(operands, NaN), fill!(results, NaN)
                @test transform(field, S) ≈ transform(field, S_reference) rtol = rtol
            end

            # a single layer as vectors
            coeffs, field = rand(Complex{NF}, spectrum), rand(NF, grid)
            @test transform(coeffs, S) ≈ transform(coeffs, S_reference) rtol = rtol
            @test transform(field, S) ≈ transform(field, S_reference) rtol = rtol
        end

        # a ring closer to the Equator can have fewer orders than one closer to the pole (the shortcuts that
        # depend on the cosine of latitude): the matrix of a band is zero where a ring doesn't have an order
        if Grid == HEALPixGrid
            LegendreShortcut = SpeedyTransforms.LegendreShortcutLinCubCoslat
            S_shortcut_reference = SpectralTransform(spectrum, grid; NF, nlayers, LegendreShortcut, dft_bands = 0, legendre_bands = 0)
            S_shortcut = SpectralTransform(spectrum, grid; NF, nlayers, LegendreShortcut, legendre_bands = 3)
            @test !issorted(S_shortcut.mmax_truncation)
            coeffs, field = rand(Complex{NF}, spectrum, nlayers), rand(NF, grid, nlayers)
            @test transform(coeffs, S_shortcut) ≈ transform(coeffs, S_shortcut_reference) rtol = rtol
            @test transform(field, S_shortcut) ≈ transform(field, S_shortcut_reference) rtol = rtol
        end

        # accumulating onto the coefficients, as the adjoint of the transform does
        S = SpectralTransform(spectrum, grid; NF, nlayers, legendre_bands = 3)
        f_north, f_south = rand(Complex{NF}, size(S.scratch_memory.north)), rand(Complex{NF}, size(S.scratch_memory.south))
        coeffs, coeffs_reference = (rand(Complex{NF}, spectrum, nlayers) for _ in 1:2)
        coeffs_reference .= coeffs
        SpeedyTransforms._legendre!(coeffs, f_north, f_south, S.scratch_memory.column, S; add = true)
        SpeedyTransforms._legendre!(coeffs_reference, f_north, f_south, S_reference.scratch_memory.column, S_reference; add = true)
        @test coeffs ≈ coeffs_reference rtol = rtol
    end
end

@testset "Clear Fourier graph cache" begin
    # no GPU graphs on CPU: nothing to reclaim, but clearing (with/without GC) must still work
    @test SpeedyTransforms.reclaim!(SpeedyTransforms.CPU()) === nothing
    @test SpeedyTransforms.clear_fourier_graph_cache!() === nothing
    @test SpeedyTransforms.clear_fourier_graph_cache!(SpeedyTransforms.CPU()) === nothing
    @test SpeedyTransforms.clear_fourier_graph_cache!(gc = false) === nothing
    @test isempty(SpeedyTransforms.GRAPH_CACHES)
end

@testset "Transform: ring weights on HEALPix grids" begin
    spectrum = Spectrum(32)
    nlat_half = 48
    alms = randn(LowerTriangularMatrix{ComplexF64}, spectrum)
    for l in 1:spectrum.lmax            # zonal harmonics are real
        alms[l, 1] = real(alms[l, 1])
    end

    roundtrip_error(S) = maximum(abs, transform(transform(alms, S), S) .- alms)

    @testset for (Grid, FullGrid) in ((HEALPixGrid, FullHEALPixGrid), (OctaHEALPixGrid, FullOctaHEALPixGrid))
        grid = Grid(nlat_half)
        S = SpectralTransform(spectrum, grid; NF = Float64)
        S_grid = SpectralTransform(spectrum, grid; NF = Float64, quadrature = GridQuadrature())
        S_ring = SpectralTransform(spectrum, grid; NF = Float64, quadrature = RingWeightsQuadrature())

        @test S.solid_angles == S_grid.solid_angles == RingGrids.get_solid_angles(grid)
        @test roundtrip_error(S_ring) < roundtrip_error(S) / 5

        # the full grid has the same latitudes and therefore the same ring weights
        S_full = SpectralTransform(spectrum, FullGrid(nlat_half); NF = Float64, quadrature = RingWeightsQuadrature())
        @test S_full.solid_angles .* RingGrids.get_nlons(FullGrid, nlat_half) ≈
            S_ring.solid_angles .* RingGrids.get_nlons(Grid, nlat_half)

        S_degree = SpectralTransform(spectrum, grid; NF = Float64, quadrature = RingWeightsQuadrature(degree = 20))
        @test S_degree.solid_angles ≈
            RingGrids.ring_weights(Grid, nlat_half; degree = 20) .* (2π ./ RingGrids.get_nlons(Grid, nlat_half))
    end

    @test_throws ArgumentError SpectralTransform(spectrum, FullGaussianGrid(48); quadrature = RingWeightsQuadrature())
end

@testset "Transform: quadrature error of the zonal mean with ring weights" begin
    # largest singular value of the difference between the identity and Legendre synthesis followed by
    # analysis at order m = 0, one degree per layer
    function zonal_quadrature_error(S)
        (; lmax) = S.spectrum
        alms = zeros(ComplexF64, S.spectrum, lmax)
        for l in 1:lmax
            alms[l, l] = 1
        end
        roundtrip = transform(transform(alms, S), S)
        return opnorm(roundtrip.data[1:lmax, :] - alms.data[1:lmax, :])
    end

    @testset for Grid in (HEALPixGrid, OctaHEALPixGrid)
        @testset for truncation in (8, 16, 32, 64, 128)
            spectrum = Spectrum(truncation)
            grid = Grid(SpeedyTransforms.get_nlat_half(truncation, 3))
            S = SpectralTransform(spectrum, grid; NF = Float64)
            S_ring = SpectralTransform(spectrum, grid; NF = Float64, quadrature = RingWeightsQuadrature())
            @test zonal_quadrature_error(S_ring) < zonal_quadrature_error(S) / 3
        end
    end
end
