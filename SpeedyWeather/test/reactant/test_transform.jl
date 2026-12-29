# The MatrixSpectralTransform is also called outside of compiled code, e.g. for the initial
# conditions, so it has to work eagerly on Reactant arrays in both directions

@testset "MatrixSpectralTransform on Reactant outside of compilation" begin
    arch = ReactantDevice()
    nlayers = 2
    spectral_grid = SpectralGrid(; architecture = arch, truncation = TRUNCATION, nlayers)
    spectral_grid_cpu = SpectralGrid(; truncation = TRUNCATION, nlayers)
    M = MatrixSpectralTransform(spectral_grid)
    M_cpu = MatrixSpectralTransform(spectral_grid_cpu)

    # grid to spectral
    field_cpu = rand(Float32, spectral_grid_cpu.grid, nlayers)
    coeffs_cpu = transform(field_cpu, M_cpu)
    coeffs = transform(on_architecture(arch, field_cpu), M)
    @test on_architecture(SpeedyWeather.CPU(), coeffs.data) ≈ coeffs_cpu.data

    # spectral to grid
    field_back_cpu = transform(coeffs_cpu, M_cpu)
    field_back = transform(coeffs, M)
    @test on_architecture(SpeedyWeather.CPU(), field_back.data) ≈ field_back_cpu.data
end

# The SpectralTransform on Reactant (SpeedyTransformsReactantExt) in its layouts: the default (Fourier transform as
# truncated DFT with the four-point symmetry in bands of rings, Legendre transform in bands of orders, one band of
# each at this resolution), with several bands, and with the matrices of all rings and all orders (`dense`: all
# rings padded to the longest, all orders to all degrees and rings). There are no FFTs on Reactant.
# Compared with the CPU transform (FFTW) eagerly (outside of compilation) and compiled, on views into a fused parent
# array as the model's variables are. The grids cover rings in north/south pairs (octahedral), all rings of equal
# length (full grid), an odd number of rings with an equator in a run of equal rings (HEALPix) and an equator ring on
# its own (OctaHEALPix, OctahedralClenshaw).
@testset "SpectralTransform on Reactant, $layout" for (layout, keywords) in pairs(
        (default = (;), bands = (; dft_bands = 3, legendre_bands = 3), dense = (; dft_bands = 0, legendre_bands = 0))
    )
    arch = ReactantDevice()
    nlayers = 3
    relative_error(a, b) = maximum(abs, Array(a) - Array(b)) / maximum(abs, Array(b))
    (; nbytes) = SpeedyWeather.SpeedyTransforms

    for Grid in (OctahedralGaussianGrid, FullGaussianGrid, HEALPixGrid, OctaHEALPixGrid, OctahedralClenshawGrid)
        spectral_grid = SpectralGrid(; architecture = arch, truncation = TRUNCATION, nlayers, Grid)
        spectral_grid_cpu = SpectralGrid(; truncation = TRUNCATION, nlayers, Grid)
        S = SpectralTransform(spectral_grid; keywords...)
        S_cpu = SpectralTransform(spectral_grid_cpu)
        @test S.gpu_graphs == false             # XLA runs a compiled program as one graph itself
        @test isnothing(S.rfft_plans_batched)   # no FFT plans, the Fourier transform is a truncated DFT
        # only the copies of the polynomials for Reactant are used, the others are empty (`length`, not `isempty`:
        # on a concrete Reactant array `isempty` checks whether its buffer was deleted, not its length)
        @test size(S.legendre_polynomials.data, 2) == 0
        @test length(S.legendre_polynomials_transposed) == 0
        @test S.full_precision                  # matrix products in the highest precision by default
        (; lmax, mmax) = S.spectrum
        (; nlat_half) = spectral_grid.grid

        # the matrices of the Fourier transform: of the bands or of all rings padded to the longest
        if layout in (:default, :bands)
            # at most the bands asked for: bands of the same size are merged (all rings of a full grid, the rings
            # of equal length of the HEALPix grids)
            @test 1 <= length(S.dft_bands.bands) <= (layout == :default || Grid == FullGaussianGrid ? 1 : 3)
            layout == :bands && Grid == OctahedralGaussianGrid && @test length(S.dft_bands.bands) == 3
            @test length(S.fourier_matrix_forward) == length(S.fourier_matrix_inverse) == 0
            # the one matrix of every band, for both directions
            @test nbytes(S.dft_bands) == sizeof(Float32) * sum(prod(SpeedyWeather.SpeedyTransforms.band_matrix_size(b)) for b in S.dft_bands.bands)
            @test length(S.dft_bands.matrices) == length(S.dft_bands.bands)
            @test !haskey(S.dft_bands.workspace, :inverse)
        else
            @test isnothing(S.dft_bands)
            dft_size = 2mmax * maximum(S.nlons) * nlat_half
            @test length(S.fourier_matrix_forward) == length(S.fourier_matrix_inverse) == dft_size
            # `show` reports the size of the data (not of the Reactant array wrapper)
            @test nbytes(S.fourier_matrix_forward) == sizeof(Float32) * dft_size
        end
        # the polynomials of the Legendre transform: of the bands or of all orders, degrees and rings
        if layout == :dense
            @test isnothing(S.legendre_bands)
            @test length(S.legendre_polynomials_dense) == 2 * mmax * ((lmax + 1) ÷ 2) * nlat_half
        else
            @test length(S.legendre_bands.bands) == (layout == :bands ? 3 : 1)
            @test length(S.legendre_polynomials_dense) == 0
        end
        description = sprint(show, S)
        @test occursin("truncated DFT", description)
        @test occursin(r"in \d+ bands? of rings", description) == !isnothing(S.dft_bands)
        @test occursin(r"in \d+ bands? of orders", description) == !isnothing(S.legendre_bands)
        @test occursin("full precision", description)
        @test size(S.scratch_memory.north, 2) == 0         # the transform needs no scratch memory on Reactant

        # no layer dimension (vectors, as single-layer variables in the model), one layer, several layers
        # (only several layers on the grids with a single equator ring, which only differ in the Fourier transform,
        # and for the layouts that aren't the default)
        several_only = Grid in (OctaHEALPixGrid, OctahedralClenshawGrid) || layout in (:bands, :dense)
        layer_cases = several_only ? ((nlayers,),) : ((), (1,), (nlayers,))
        for layers in layer_cases
            field_cpu = rand(Float32, spectral_grid_cpu.grid, layers...)
            coeffs_cpu = transform(field_cpu, S_cpu)
            field_back_cpu = transform(coeffs_cpu, S_cpu; unscale_coslat = true)

            # outside of compilation
            coeffs = transform(on_architecture(arch, field_cpu), S)
            field_back = transform(coeffs, S; unscale_coslat = true)
            @test relative_error(coeffs.data, coeffs_cpu.data) < 1.0e-5
            @test relative_error(field_back.data, field_back_cpu.data) < 1.0e-5

            # compiled, both directions in one program, input a view into a fused parent array
            K = prod(layers; init = 1)
            parent_cpu = zeros(Float32, spectral_grid_cpu.grid, K + 2)
            parent_cpu.data[:, 2:(K + 1)] .= reshape(field_cpu.data, :, K)
            parent = on_architecture(arch, parent_cpu)
            columns = isempty(layers) ? 2 : (2:(K + 1))
            field_view = Field(view(parent.data, :, columns), spectral_grid.grid)
            coeffs2 = zeros(ComplexF32, spectral_grid.spectrum, layers...)
            field2 = zeros(Float32, spectral_grid.grid, layers...)
            function roundtrip!(coeffs, field_out, field_in, S)
                transform!(coeffs, field_in, S)
                transform!(field_out, coeffs, S; unscale_coslat = true)
                return nothing
            end
            compiled_roundtrip! = @compile compile_options = SpeedyWeather.reactant_compile_options() roundtrip!(coeffs2, field2, field_view, S)
            compiled_roundtrip!(coeffs2, field2, field_view, S)
            @test relative_error(coeffs2.data, coeffs_cpu.data) < 1.0e-5
            @test relative_error(field2.data, field_back_cpu.data) < 1.0e-5
        end
    end
end

# The quadrature is recomputed on the host when a transform is traced (the zonal-mean shift of the truncated DFT),
# so the ring weights have to reach all layouts
@testset "SpectralTransform on Reactant with ring weights, $layout" for (layout, keywords) in pairs(
        (default = (;), bands = (; dft_bands = 3, legendre_bands = 3), dense = (; dft_bands = 0, legendre_bands = 0))
    )
    arch = ReactantDevice()
    nlayers = 2
    relative_error(a, b) = maximum(abs, Array(a) - Array(b)) / maximum(abs, Array(b))
    quadrature = RingWeightsQuadrature()
    spectral_grid = SpectralGrid(; architecture = arch, truncation = TRUNCATION, nlayers, Grid = HEALPixGrid)
    spectral_grid_cpu = SpectralGrid(; truncation = TRUNCATION, nlayers, Grid = HEALPixGrid)
    S = SpectralTransform(spectral_grid; quadrature, keywords...)
    S_cpu = SpectralTransform(spectral_grid_cpu; quadrature)

    # offset so that the zonal mean, which the shift adds back with the weights, is large
    field_cpu = rand(Float32, spectral_grid_cpu.grid, nlayers) .+ 100
    coeffs_cpu = transform(field_cpu, S_cpu)
    field_back_cpu = transform(coeffs_cpu, S_cpu; unscale_coslat = true)

    # outside of compilation
    field = on_architecture(arch, field_cpu)
    coeffs = transform(field, S)
    field_back = transform(coeffs, S; unscale_coslat = true)
    @test relative_error(coeffs.data, coeffs_cpu.data) < 1.0e-5
    @test relative_error(field_back.data, field_back_cpu.data) < 1.0e-5

    # compiled
    coeffs2 = zeros(ComplexF32, spectral_grid.spectrum, nlayers)
    field2 = zeros(Float32, spectral_grid.grid, nlayers)
    function ring_weights_roundtrip!(coeffs, field_out, field_in, S)
        transform!(coeffs, field_in, S)
        transform!(field_out, coeffs, S; unscale_coslat = true)
        return nothing
    end
    compiled_roundtrip! = @compile compile_options = SpeedyWeather.reactant_compile_options() ring_weights_roundtrip!(coeffs2, field2, field, S)
    compiled_roundtrip!(coeffs2, field2, field, S)
    @test relative_error(coeffs2.data, coeffs_cpu.data) < 1.0e-5
    @test relative_error(field2.data, field_back_cpu.data) < 1.0e-5
end

# The Fourier transform as truncated DFT (the Fourier transform on Reactant) against FFTs, for correctness and
# precision: its matrices and the traced Fourier stages ring by ring against the Fourier transform of the CPU
# SpectralTransform (FFTW), and the whole transform against the CPU SpectralTransform in Float64 (agrees to
# rounding) and Float32 (its error vs a Float64 reference not larger than that of the transform with FFTW).
const SpeedyTransformsReactantExt = Base.get_extension(SpeedyWeather.SpeedyTransforms, :SpeedyTransformsReactantExt)

"""Fourier coefficients (nlat_half, mmax, 2, K) of the northern (1) and southern (2) rings of `data` from the Fourier
transform of the CPU SpectralTransform `S` (FFTW), weighted with the solid angles and rotated back by the longitude
offsets as its Legendre transform does, orders m = 0..mmax-1."""
function fftw_forward_spectra(data::AbstractMatrix, S)
    (; nfreq_max, lon_offsets, solid_angles) = S
    nlat_half, mmax, K = S.grid.nlat_half, S.spectrum.mmax, size(data, 2)
    f_north, f_south = zeros(ComplexF64, nfreq_max, K, nlat_half), zeros(ComplexF64, nfreq_max, K, nlat_half)
    SpeedyWeather.SpeedyTransforms._fourier!(f_north, f_south, Field(Float64.(data), S.grid), S)
    weights = reshape(solid_angles[1:nlat_half]' .* conj.(lon_offsets), mmax, 1, nlat_half)
    weighted(f) = permutedims(weights .* f[1:mmax, :, :], (3, 1, 2))     # (nlat_half, mmax, K)
    return cat(reshape(weighted(f_north), nlat_half, mmax, 1, K), reshape(weighted(f_south), nlat_half, mmax, 1, K); dims = 3)
end

"""Grid points (npoints, K) from the Fourier coefficients `spectra` (mmax, nlat_half, 2, K) of the northern (1) and
southern (2) rings, rotated by the longitude offsets as the Legendre transform of the CPU SpectralTransform `S` does,
with its inverse Fourier transform (FFTW)."""
function fftw_inverse_grid(spectra::AbstractArray{<:Complex, 4}, S)
    (; nfreq_max, lon_offsets) = S
    nlat_half, mmax, K = S.grid.nlat_half, S.spectrum.mmax, size(spectra, 4)
    g_north, g_south = zeros(ComplexF64, nfreq_max, K, nlat_half), zeros(ComplexF64, nfreq_max, K, nlat_half)
    g_north[1:mmax, :, :] .= permutedims(lon_offsets .* spectra[:, :, 1, :], (1, 3, 2))
    g_south[1:mmax, :, :] .= permutedims(lon_offsets .* spectra[:, :, 2, :], (1, 3, 2))
    field = zeros(Float64, S.grid, K)
    SpeedyWeather.SpeedyTransforms._fourier!(field, g_north, g_south, S)
    return field.data
end

@testset "Truncated DFT against FFTW" begin
    arch = ReactantDevice()
    K = 3
    relative_error(a, b) = maximum(abs, Array(a) .- Array(b)) / maximum(abs, Array(b))
    grids = (OctahedralGaussianGrid, FullGaussianGrid, HEALPixGrid, OctaHEALPixGrid, FullClenshawGrid, OctahedralClenshawGrid)

    # the matrices on the host, ring by ring vs FFTW rfft/brfft (with the weights and rotations of the FFT path)
    @testset "DFT matrices, $Grid" for Grid in grids
        S = SpectralTransform(SpectralGrid(; truncation = TRUNCATION, nlayers = 1, Grid, NF = Float64))
        (; mmax) = S.spectrum
        forward, inverse = SpeedyTransformsReactantExt.fourier_matrices(S.nlons, S.lon_offsets, S.solid_angles, mmax)
        data = randn(sum(length, S.rings), K)
        spectra = randn(ComplexF64, mmax, S.grid.nlat_half, 2, K)
        spectra_fftw = fftw_forward_spectra(data, S)
        data_fftw = fftw_inverse_grid(spectra, S)
        for j in 1:S.grid.nlat_half, hemisphere in 1:2
            ring = hemisphere == 1 ? j : S.nlat - j + 1
            hemisphere == 2 && ring == j && continue
            nlon = S.nlons[j]
            parts = forward[:, 1:nlon, j] * data[S.rings[ring], :]
            @test complex.(parts[1:mmax, :], parts[(mmax + 1):end, :]) ≈ spectra_fftw[j, :, hemisphere, :] rtol = 1.0e-13
            ring_data = inverse[1:nlon, :, j] * vcat(real.(spectra[:, j, hemisphere, :]), imag.(spectra[:, j, hemisphere, :]))
            @test ring_data ≈ data_fftw[S.rings[ring], :] rtol = 1.0e-13
            @test all(iszero, inverse[(nlon + 1):end, :, j])   # nothing beyond the ring
            @test all(iszero, forward[:, (nlon + 1):end, j])
        end
    end

    # the traced Fourier stages on Reactant (the truncated DFT of all rings and in bands of rings, which share
    # their interface) vs FFTW, ring by ring. Without the zonal-mean shift (tested in its own testset below): on
    # zero-mean random data, the shift and its add-back to m = 0 cancel, which raises the Float32 error of the DFT
    # of all rings (shifted by a ring's first point) about 5x, past the tolerance in a few % of draws
    (; dft_fourier_forward, dft_fourier_inverse, bands_fourier_forward, bands_fourier_inverse) = SpeedyTransformsReactantExt
    @testset "Traced Fourier stages, $fourier_forward, $Grid, $NF" for (fourier_forward, fourier_inverse, dft_bands) in
            ((dft_fourier_forward, dft_fourier_inverse, 0), (bands_fourier_forward, bands_fourier_inverse, 3)),
            Grid in (OctahedralGaussianGrid, HEALPixGrid, OctahedralClenshawGrid), NF in (Float64, Float32)
        spectral_grid = SpectralGrid(; truncation = TRUNCATION, nlayers = K, Grid, NF, architecture = arch)
        S = SpectralTransform(spectral_grid; dft_bands, dft_shift = false)     # the matrices of the DFT of all rings or of its bands
        S64 = SpectralTransform(SpectralGrid(; truncation = TRUNCATION, nlayers = K, Grid, NF = Float64))
        (; mmax) = S.spectrum
        nlat_half = spectral_grid.grid.nlat_half
        tolerance = NF == Float64 ? 1.0e-13 : 2.0e-6

        data = randn(NF, spectral_grid.npoints, K)
        parts = Array(@jit compile_options = SpeedyWeather.reactant_compile_options() fourier_forward(Reactant.to_rarray(data), S))
        @test size(parts) == (nlat_half, mmax, 2, 2, K)
        @test relative_error(complex.(parts[:, :, 1, :, :], parts[:, :, 2, :, :]), fftw_forward_spectra(data, S64)) < tolerance

        spectra = Complex{NF}.(randn(ComplexF64, mmax, nlat_half, 2, K))
        parts = cat(reshape(real.(spectra), mmax, nlat_half, 1, 2, K), reshape(imag.(spectra), mmax, nlat_half, 1, 2, K); dims = 3)
        data = Array(@jit compile_options = SpeedyWeather.reactant_compile_options() fourier_inverse(Reactant.to_rarray(parts), S))
        @test relative_error(data, fftw_inverse_grid(ComplexF64.(spectra), S64)) < tolerance
    end

    # the whole transform on Reactant in its layouts vs the transform on the CPU (FFTW). Float64: equal up to
    # rounding. Float32: the error vs the Float64 FFTW transform not larger (up to a factor for the randomness)
    # than FFTW's
    @testset "Transform with DFT vs FFTW, $Grid" for Grid in grids
        spectral_grid64 = SpectralGrid(; truncation = TRUNCATION, nlayers = K, Grid, NF = Float64)
        S64 = SpectralTransform(spectral_grid64)
        field64 = rand(Float64, spectral_grid64.grid, K)
        coeffs64 = transform(field64, S64)
        field_back64 = transform(coeffs64, S64; unscale_coslat = true)

        for NF in (Float64, Float32)
            spectral_grid_cpu = SpectralGrid(; truncation = TRUNCATION, nlayers = K, Grid, NF)
            spectral_grid = SpectralGrid(; truncation = TRUNCATION, nlayers = K, Grid, NF, architecture = arch)
            field_cpu = Field(NF.(field64.data), spectral_grid_cpu.grid)
            coeffs_cpu = LowerTriangularArray(Complex{NF}.(coeffs64.data), spectral_grid_cpu.spectrum)

            results = map(
                (
                    default = SpectralTransform(spectral_grid),     # one band of rings and of orders at this resolution
                    bands = SpectralTransform(spectral_grid; dft_bands = 3, legendre_bands = 3),
                    dense = SpectralTransform(spectral_grid; dft_bands = 0, legendre_bands = 0),
                    fftw = SpectralTransform(spectral_grid_cpu),
                )
            ) do S
                coeffs = transform(on_architecture(S.architecture, field_cpu), S)
                field = transform(on_architecture(S.architecture, coeffs_cpu), S; unscale_coslat = true)
                (on_architecture(SpeedyWeather.CPU(), coeffs.data), on_architecture(SpeedyWeather.CPU(), field.data))
            end

            if NF == Float64
                for direction in 1:2, dft in (results.default, results.bands, results.dense)
                    @test relative_error(dft[direction], results.fftw[direction]) < 1.0e-13
                end
            else
                for (direction, reference) in ((1, coeffs64.data), (2, field_back64.data)), dft in (results.default, results.bands, results.dense)
                    error_dft = relative_error(dft[direction], reference)
                    error_fftw = relative_error(results.fftw[direction], reference)
                    @test error_dft < 1.0e-6
                    @test error_dft < 4 * error_fftw
                end
            end
        end
    end
end

# The bands of the transform on Reactant: the truncated DFT in bands of consecutive latitude rings, each padded only
# to its own longest ring and highest order (`dft_bands`), and the Legendre transform in bands of consecutive
# orders, each with only the degrees of its lowest order and the rings that have it (`legendre_bands`). Their
# defaults, and the precision of the matrix products (`full_precision`).
@testset "Bands and precision of the transform, $Grid" for Grid in (OctahedralGaussianGrid, HEALPixGrid)
    arch = ReactantDevice()
    spectral_grid = SpectralGrid(; architecture = arch, truncation = TRUNCATION, nlayers = 2, Grid)
    spectral_grid_cpu = SpectralGrid(; truncation = TRUNCATION, nlayers = 2, Grid)
    (; lmax, mmax) = spectral_grid.spectrum
    (; nlat_half) = spectral_grid.grid

    S = SpectralTransform(spectral_grid; dft_bands = 4, legendre_bands = 4)
    ring_bands, order_bands = S.dft_bands.bands, S.legendre_bands.bands
    @test 1 <= length(ring_bands) <= 4
    @test reduce(vcat, [collect(band.rings) for band in ring_bands]) == 1:nlat_half        # every ring once
    @test all(band -> band.npairs == maximum(S.nlons[band.rings]) ÷ 2, ring_bands)         # padded to its longest ring
    @test all(band -> band.N_orders == min(mmax, band.npairs + 1), ring_bands)              # up to its Nyquist frequency
    @test length(order_bands) == 4
    @test reduce(vcat, [collect(band.orders) for band in order_bands]) == 1:mmax           # every order once
    # only the degrees l >= m of the lowest order of a band (per parity), the rings from the first that has it
    @test all(band -> band.ndegrees == (lmax - first(band.orders) + 2) ÷ 2, order_bands)
    @test all(band -> band.rings == findfirst(>=(first(band.orders) - 1), S.mmax_truncation):nlat_half, order_bands)
    @test [length(P) for P in S.legendre_bands.polynomials] == [length(band.rings) * band.ndegrees * length(band.orders) * 2 for band in order_bands]

    # more bands than rings or orders: one ring or order per band at most
    S = SpectralTransform(spectral_grid; dft_bands = 1000, legendre_bands = 1000)
    @test length(S.dft_bands.bands) <= nlat_half
    @test length(S.legendre_bands.bands) == mmax

    # defaults: the more bands of each the higher the truncation (one at low resolution), none on other
    # architectures
    (; DEFAULT_BANDS, DEFAULT_BANDS_ABOVE, default_dft_bands, default_legendre_bands) = SpeedyWeather.SpeedyTransforms
    grid = spectral_grid.grid
    @test first(DEFAULT_BANDS).second == 1
    @test issorted([first.(DEFAULT_BANDS)...]) && issorted([last.(DEFAULT_BANDS)..., DEFAULT_BANDS_ABOVE])
    for (truncation, bands) in DEFAULT_BANDS       # up to and including the truncation
        spectrum = Spectrum(; truncation, architecture = arch)
        @test default_dft_bands(arch, spectrum, grid) == default_legendre_bands(arch, spectrum) == bands
    end
    high = Spectrum(truncation = last(DEFAULT_BANDS).first + 1; architecture = arch)
    @test default_dft_bands(arch, high, grid) == default_legendre_bands(arch, high) == DEFAULT_BANDS_ABOVE
    @test default_dft_bands(SpeedyWeather.CPU(), high, spectral_grid_cpu.grid) == default_legendre_bands(SpeedyWeather.CPU(), high) == 0
    S_cpu = SpectralTransform(spectral_grid_cpu)
    @test isnothing(S_cpu.dft_bands) && isnothing(S_cpu.legendre_bands)
    # the same bands and matrices on the other architectures, there with kernels (tested in SpeedyTransforms)
    S_cpu_bands = SpectralTransform(spectral_grid_cpu; dft_bands = 4)
    S_bands = SpectralTransform(spectral_grid; dft_bands = 4)
    @test S_cpu_bands.dft_bands.bands == S_bands.dft_bands.bands
    # ... of which the kernels keep one for all rings of a band that are alike (a full grid), Reactant one
    # per ring
    (; band_matrix_size) = SpeedyWeather.SpeedyTransforms
    @test [length(W) for W in S_bands.dft_bands.matrices] == [prod(band_matrix_size(band)) for band in S_bands.dft_bands.bands]
    @test all(zip(S_bands.dft_bands.bands, S_bands.dft_bands.matrices, S_cpu_bands.dft_bands.matrices)) do (band, W, W_cpu)
        nrows, nquads, _ = band_matrix_size(band)
        nmatrix = length(W_cpu) ÷ (nrows * nquads * 4)      # all rings of the band, or one that they share
        reshape(Array(W), nrows, nquads, length(band.rings), 4)[:, :, 1:nmatrix, :] ≈ reshape(W_cpu, nrows, nquads, nmatrix, 4)
    end
    # the Legendre transform in bands of orders has the same bands and matrices on every architecture, on
    # Reactant without the index tables and scratch memory of the kernels
    S_bands, S_cpu_bands = SpectralTransform(spectral_grid; legendre_bands = 4), SpectralTransform(spectral_grid_cpu; legendre_bands = 4)
    @test S_bands.legendre_bands.bands == S_cpu_bands.legendre_bands.bands
    @test all(Array(P) == P_cpu for (P, P_cpu) in zip(S_bands.legendre_bands.polynomials, S_cpu_bands.legendre_bands.polynomials))
    @test isnothing(S_bands.legendre_bands.workspace) && !isnothing(S_cpu_bands.legendre_bands.workspace)
    @test_throws MethodError SpectralTransform(spectral_grid; fourier_dft = false)                     # no FFTs on Reactant
    @test_throws ArgumentError SpectralTransform(spectral_grid; legendre_bands = -1)

    # precision: the matrix products of the transform are in the highest precision by default, with
    # `full_precision = false` in the default of the device. On the CPU backend both give the same.
    relative_error(a, b) = maximum(abs, Array(a) - Array(b)) / maximum(abs, Array(b))
    field_cpu = rand(Float32, spectral_grid_cpu.grid, 2) .+ 100
    coeffs_cpu = transform(field_cpu, S_cpu)
    field = on_architecture(arch, field_cpu)
    for full_precision in (true, false), bands in (0, 2)
        S = SpectralTransform(spectral_grid; full_precision, dft_bands = bands, legendre_bands = bands)
        @test S.full_precision == full_precision
        @test occursin(full_precision ? "full precision" : "default of the device", sprint(show, S))
        @test relative_error(transform(field, S).data, coeffs_cpu.data) < 1.0e-5
        # all four matrix products of a transform there and back ask for the highest precision, or none
        coeffs = zeros(ComplexF32, spectral_grid.spectrum, 2)
        function roundtrip!(coeffs, field, S)
            transform!(coeffs, field, S)
            transform!(field, coeffs, S)
            return nothing
        end
        products = filter(contains("stablehlo.dot_general"), split(repr(@code_hlo roundtrip!(coeffs, copy(field), S)), "\n"))
        # one product per stage and direction, in bands one per band (bands of rings of the same size are merged)
        @test length(products) == (bands == 0 ? 4 : 2 * (length(S.dft_bands.bands) + length(S.legendre_bands.bands)))
        @test count(contains("precision = [HIGHEST, HIGHEST]"), products) == (full_precision ? length(products) : 0)
    end
end

# all rings of a full grid have the same length: one band of rings, whatever is asked for
@testset "Bands of rings on a full grid" begin
    S = SpectralTransform(SpectralGrid(; architecture = ReactantDevice(), truncation = TRUNCATION, Grid = FullGaussianGrid); dft_bands = 4)
    @test length(S.dft_bands.bands) == 1
end

# The zonal-mean shift of the truncated DFT (`dft_shift`): a per-ring shift subtracted before the matrix product and
# added back to m = 0, so that the product doesn't accumulate the ring sums sequentially in Float32. Tested in bands of
# rings (where the shift is the mean of the four points of a ring's first quad, as in the kernels on the CPU and on
# GPUs) and without bands (where it is the ring's first point). A field constant along every ring has residuals of
# exactly zero after the shift, so all its coefficients of order m > 0 are exactly zero.
@testset "SpectralTransform on Reactant with the zonal-mean shift, $layout" for (layout, keywords) in pairs(
        (bands = (; dft_shift = true), dense = (; dft_bands = 0, dft_shift = true))
    )
    arch = ReactantDevice()
    nlayers = 2
    relative_error(a, b) = maximum(abs, Array(a) - Array(b)) / maximum(abs, Array(b))
    for Grid in (OctahedralGaussianGrid,)
        spectral_grid = SpectralGrid(; architecture = arch, truncation = TRUNCATION, nlayers, Grid)
        spectral_grid_cpu = SpectralGrid(; truncation = TRUNCATION, nlayers, Grid)
        S = SpectralTransform(spectral_grid; keywords...)
        S_cpu = SpectralTransform(spectral_grid_cpu)
        @test S.dft_shift
        @test SpectralTransform(spectral_grid).dft_shift           # on by default
        @test !SpectralTransform(spectral_grid; dft_shift = false).dft_shift
        @test occursin("zonal-mean shift", sprint(show, S))
        @test (layout == :dense) == isnothing(S.dft_bands)

        # the transform without the shift up to rounding, in both directions, eagerly and compiled
        field_cpu = rand(Float32, spectral_grid_cpu.grid, nlayers)
        coeffs_cpu = transform(field_cpu, S_cpu)
        field_back_cpu = transform(coeffs_cpu, S_cpu; unscale_coslat = true)
        field = on_architecture(arch, field_cpu)
        coeffs = transform(field, S)
        field_back = transform(coeffs, S; unscale_coslat = true)
        @test relative_error(coeffs.data, coeffs_cpu.data) < 1.0e-5
        @test relative_error(field_back.data, field_back_cpu.data) < 1.0e-5

        coeffs2 = zeros(ComplexF32, spectral_grid.spectrum, nlayers)
        field2 = zeros(Float32, spectral_grid.grid, nlayers)
        function shifted_roundtrip!(coeffs, field_out, field_in, S)
            transform!(coeffs, field_in, S)
            transform!(field_out, coeffs, S; unscale_coslat = true)
            return nothing
        end
        compiled_roundtrip! = @compile compile_options = SpeedyWeather.reactant_compile_options() shifted_roundtrip!(coeffs2, field2, field, S)
        compiled_roundtrip!(coeffs2, field2, field, S)
        @test relative_error(coeffs2.data, coeffs_cpu.data) < 1.0e-5
        @test relative_error(field2.data, field_back_cpu.data) < 1.0e-5

        # a field constant along every ring: zero residuals, all coefficients of the orders m > 0 exactly zero,
        # the zonal mean (the first `lmax` coefficients, order m = 0) that of the CPU up to rounding
        zonal_cpu = zeros(Float32, spectral_grid_cpu.grid, nlayers)
        latd = SpeedyWeather.RingGrids.get_latd(spectral_grid_cpu.grid)
        for (j, ring) in enumerate(SpeedyWeather.RingGrids.eachring(spectral_grid_cpu.grid)), k in 1:nlayers
            zonal_cpu.data[ring, k] .= 250 + 30 * cosd(latd[j]) + k
        end
        zonal_coeffs = Array(transform(on_architecture(arch, zonal_cpu), S).data)
        zonal_coeffs_cpu = transform(zonal_cpu, S_cpu).data
        (; lmax) = spectral_grid.spectrum
        @test all(iszero, zonal_coeffs[(lmax + 1):end, :])
        @test relative_error(zonal_coeffs[1:lmax, :], zonal_coeffs_cpu[1:lmax, :]) < 1.0e-5
    end
end
