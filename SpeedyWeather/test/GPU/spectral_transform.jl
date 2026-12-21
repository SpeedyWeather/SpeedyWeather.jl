
@testset "GPU MatrixSpectralTransform roundtrip " begin
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 8, architecture = GPU())
    M = MatrixSpectralTransform(spectral_grid)

    # first roundtrip
    L = randn(ComplexF32, spectral_grid.spectrum, 8)
    field = zeros(Float32, spectral_grid.grid, 8)
    transform!(field, L, M)
    transform!(L, field, M)

    # 2nd roundtrip
    L2 = deepcopy(L)
    transform!(field, L, M)
    transform!(L, field, M)

    @test L ≈ L2
end

@testset "GPU MatrixSpectralTransform: transform! on views into a larger backing array" begin
    # `vars.grid.<var>`/`vars.prognostic.<var>` in a real model are commonly *views* into a larger
    # shared/fused backing array, not top-level CuArrays. Regression test for a bug where
    # `MatrixSpectralTransform.transform!`'s internal `reshape` wrapped such a view in a
    # `Base.ReshapedArray` that caused an error
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 8, architecture = GPU())
    M = MatrixSpectralTransform(spectral_grid)
    nlayers = spectral_grid.nlayers

    # reference: plain top-level arrays, the path that always worked
    coeffs_ref = randn(ComplexF32, spectral_grid.spectrum, nlayers)
    field_ref = transform(coeffs_ref, M)

    # the same coefficients, but embedded as a *view*
    nbatch, batch_idx = 3, 2
    layer_range = (nlayers + 1):(2nlayers)

    coeffs_backing = zeros(ComplexF32, spectral_grid.spectrum, 2nlayers, nbatch)
    coeffs_data = view(view(coeffs_backing.data, :, layer_range, :), :, :, batch_idx)
    @test parent(coeffs_data) !== coeffs_data      # guard: genuinely a nested view, not optimized away
    coeffs_data .= coeffs_ref.data
    coeffs_view = LowerTriangularArray(coeffs_data, spectral_grid.spectrum)

    field_backing = zeros(Float32, spectral_grid.grid, 2nlayers, nbatch)
    field_data = view(view(field_backing.data, :, layer_range, :), :, :, batch_idx)
    @test parent(field_data) !== field_data
    field_view = Field(field_data, spectral_grid.grid)

    # spectral -> grid, writing into a field view. Compare `.data` (transferred to CPU) rather
    # than the `Field`/`LowerTriangularArray` wrappers directly: `isapprox` on those falls back to
    # a generic, scalar-indexing `norm`, which errors on GPU regardless of correctness.
    transform!(field_view, coeffs_view, M)
    @test Array(field_view.data) ≈ Array(field_ref.data)
    # the result actually landed in the shared backing buffer (a true view, not a detached copy)
    @test Array(field_backing.data)[:, layer_range, batch_idx] ≈ Array(field_ref.data)

    # grid -> spectral, writing into a coeffs view
    coeffs_from_field_ref = transform(field_ref, M)
    coeffs_backing2 = zeros(ComplexF32, spectral_grid.spectrum, 2nlayers, nbatch)
    coeffs_data2 = view(view(coeffs_backing2.data, :, layer_range, :), :, :, batch_idx)
    @test parent(coeffs_data2) !== coeffs_data2
    coeffs_view2 = LowerTriangularArray(coeffs_data2, spectral_grid.spectrum)

    transform!(coeffs_view2, field_ref, M)
    @test Array(coeffs_view2.data) ≈ Array(coeffs_from_field_ref.data)
    @test Array(coeffs_backing2.data)[:, layer_range, batch_idx] ≈ Array(coeffs_from_field_ref.data)
end

spectral_resolutions = (32,) #, 63, 127)
nlayers_list = (8,) # 8, 32]
# TODO: at the moment only tests for even grids (no ring on equator) pass for some reason
grid_list = [
    FullGaussianGrid,
    # FullClenshawGrid,
    OctahedralGaussianGrid,
    OctahedralClenshawGrid,
    # HEALPixGrid,
    # OctaHEALPixGrid,
]
# CUDA.cu now implicitly converts to Float32 so that's the only relevant type to
# test here
NFs = (Float32,)


# Function to generate random inputs
# `kwargs` are passed on to the transform on the GPU, e.g. `dft_bands = 0` for the tests of its FFTs
function get_test_data(; truncation, nlayers, Grid, NF, kwargs...)
    # We use dealiasing=3 to ensure that the transform is exact for both
    # Clenshaw and Gaussian grids
    spectral_grid_cpu = SpectralGrid(; NF, truncation, nlayers, Grid, dealiasing = 3)
    spectral_grid_gpu = SpectralGrid(; NF, truncation, nlayers, Grid, architecture = SpeedyWeather.GPU, dealiasing = 3)

    S_cpu = SpectralTransform(spectral_grid_cpu)
    S_gpu = SpectralTransform(spectral_grid_gpu; kwargs...)

    field_cpu = rand(
        NF, spectral_grid_cpu.grid,
        spectral_grid_cpu.nlayers
    )
    coeffs_cpu = rand(
        LowerTriangularArray{Complex{NF}},
        spectral_grid_cpu.spectrum,
        spectral_grid_cpu.nlayers
    )

    grid_gpu = on_architecture(S_gpu.architecture, field_cpu)
    spec_gpu = on_architecture(S_gpu.architecture, coeffs_cpu)

    return S_cpu, S_gpu, field_cpu, grid_gpu, coeffs_cpu, spec_gpu
end


@testset "Whole transform: test a round trip" begin
    @testset for NF in NFs
        @testset for truncation in spectral_resolutions
            @testset for nlayers in nlayers_list
                @testset for Grid in grid_list
                    # Generate test data
                    S_cpu, S_gpu, grid_cpu, grid_gpu, spec_cpu, spec_gpu = get_test_data(
                        truncation = truncation, nlayers = nlayers, Grid = Grid, NF = NF
                    )

                    gpu_arch = S_gpu.architecture
                    cpu_arch = S_cpu.architecture

                    # Full return journey starting from grid
                    spec_ = SpeedyTransforms.transform(grid_cpu, S_cpu)
                    grid_cpu_roundtrip = SpeedyTransforms.transform(spec_, S_cpu)
                    # @test grid_cpu ≈ grid_test
                    # grid_cpu = grid_test

                    # Full return journey starting from spec
                    grid_ = SpeedyTransforms.transform(spec_cpu, S_cpu)
                    spec_cpu_roundtrip = SpeedyTransforms.transform(grid_, S_cpu)
                    # @test spec_cpu ≈ spec_test
                    # spec_cpu = spec_test

                    # Copy to GPU and repeat the test. We use initally
                    # transformed data so that the imaginary components of the
                    # m=1 specs are zero.
                    grid_gpu = on_architecture(gpu_arch, grid_cpu)
                    spec_gpu = on_architecture(gpu_arch, spec_cpu)
                    grid_gpu_test = on_architecture(gpu_arch, grid_cpu)
                    spec_gpu_test = on_architecture(gpu_arch, spec_cpu)

                    # Full return journey starting from grid on GPU
                    transform!(spec_gpu_test, grid_gpu, S_gpu)
                    transform!(grid_gpu_test, spec_gpu_test, S_gpu)
                    grid_test = on_architecture(cpu_arch, grid_gpu_test)
                    @test grid_cpu_roundtrip ≈ grid_test rtol = sqrt(eps(Float32))

                    # Full return journey starting from spec on GPU
                    transform!(grid_gpu_test, spec_gpu, S_gpu)
                    transform!(spec_gpu_test, grid_gpu_test, S_gpu)
                    spec_test = on_architecture(cpu_arch, spec_gpu_test)
                    @test spec_cpu_roundtrip ≈ spec_test rtol = sqrt(eps(Float32))
                end
            end
        end
    end
end

@testset "Whole transform: works in 2D" begin
    S_cpu, S_gpu, field_cpu, field_gpu, spec_cpu, spec_gpu = get_test_data(
        truncation = spectral_resolutions[1], nlayers = nlayers_list[1], Grid = grid_list[1], NF = NFs[1]
    )

    cpu_arch = S_cpu.architecture

    field_2d_cpu = field_cpu[:, 1]
    spec_2d_cpu = spec_cpu[:, 1]

    spec_2d_cpu_res = transform(field_2d_cpu, S_cpu)
    field_2d_cpu_res = transform(spec_2d_cpu, S_cpu)

    field_2d_gpu = field_gpu[:, 1]
    spec_2d_gpu = spec_gpu[:, 1]

    spec_2d_gpu_res = transform(field_2d_gpu, S_gpu)
    field_2d_gpu_res = transform(spec_2d_gpu, S_gpu)

    @test field_2d_cpu_res ≈ on_architecture(cpu_arch, field_2d_gpu_res)
    @test spec_2d_cpu_res ≈ on_architecture(cpu_arch, spec_2d_gpu_res)

    # allocating version
    # GPU
    spec_2d_gpu_res_alloc = transform(field_2d_gpu)
    field_2d_gpu_res_alloc = transform(spec_2d_gpu)

    # CPU
    spec_2d_cpu_res_alloc = transform(field_2d_cpu)
    field_2d_cpu_res_alloc = transform(spec_2d_cpu)

    @test spec_2d_cpu_res_alloc ≈ on_architecture(cpu_arch, spec_2d_gpu_res_alloc)
    @test field_2d_cpu_res_alloc ≈ on_architecture(cpu_arch, field_2d_gpu_res_alloc)
end

@testset "Whole transform: single-layer step view" begin
    # `get_step(vars.prognostic.pressure, 1)` hands `transform` a LowerTriangularMatrix whose
    # `.data` is a 1D view, a slightly different code path, so we test again seperatly here
    NF, truncation, Grid = NFs[1], spectral_resolutions[1], grid_list[1]
    spectral_grid_cpu = SpectralGrid(; NF, truncation, nlayers = 1, Grid, dealiasing = 3)
    spectral_grid_gpu = SpectralGrid(; NF, truncation, nlayers = 1, Grid, architecture = SpeedyWeather.GPU, dealiasing = 3)

    S_cpu = SpectralTransform(spectral_grid_cpu)
    S_gpu = SpectralTransform(spectral_grid_gpu)
    cpu_arch = S_cpu.architecture

    # lm x nsteps, like a prognostic surface pressure with a leapfrog step dimension
    pressure_cpu = rand(LowerTriangularArray{Complex{NF}}, spectral_grid_cpu.spectrum, SpeedyWeather.ArrayDimensions.LMT(), 2)
    pressure_gpu = on_architecture(S_gpu.architecture, pressure_cpu)

    lnpₛ_cpu = get_step(pressure_cpu, 1)
    lnpₛ_gpu = get_step(pressure_gpu, 1)
    @test ndims(lnpₛ_gpu.data) == 1     # the 1D-data case that broke kernel compilation

    # inverse Legendre transform in isolation, so a failure here localises to the kernel
    # rather than to the Fourier stage that follows
    g_north_cpu, g_south_cpu = zero(S_cpu.scratch_memory.north), zero(S_cpu.scratch_memory.south)
    g_north_gpu, g_south_gpu = zero(S_gpu.scratch_memory.north), zero(S_gpu.scratch_memory.south)
    SpeedyTransforms._legendre!(g_north_cpu, g_south_cpu, lnpₛ_cpu, S_cpu.scratch_memory.column, S_cpu)
    SpeedyTransforms._legendre!(g_north_gpu, g_south_gpu, lnpₛ_gpu, S_gpu.scratch_memory.column, S_gpu)
    @test g_north_cpu[:, 1:1, :] ≈ on_architecture(cpu_arch, g_north_gpu)[:, 1:1, :] rtol = sqrt(eps(Float32))
    @test g_south_cpu[:, 1:1, :] ≈ on_architecture(cpu_arch, g_south_gpu)[:, 1:1, :] rtol = sqrt(eps(Float32))

    # spectral -> grid
    field_cpu = transform(lnpₛ_cpu, S_cpu)
    field_gpu = transform(lnpₛ_gpu, S_gpu)
    @test field_cpu ≈ on_architecture(cpu_arch, field_gpu) rtol = sqrt(eps(Float32))

    # and back, grid -> spectral
    spec_cpu = transform(field_cpu, S_cpu)
    spec_gpu = transform(field_gpu, S_gpu)
    @test spec_cpu ≈ on_architecture(cpu_arch, spec_gpu) rtol = sqrt(eps(Float32))
end

@testset "legendre kernels: compare to CPU" begin
    # Both GPU Legendre kernels write every output they are responsible for instead of
    # accumulating into a pre-zeroed array, so the scratch memory and the output coefficients are
    # dirtied first: anything the kernels fail to write shows up as a mismatch rather than being
    # masked by a leftover zero.
    NF = Float32
    @testset for Grid in (FullGaussianGrid, OctahedralGaussianGrid)
        @testset for nlayers in (1, 4)
            spectral_grid_cpu = SpectralGrid(; NF, truncation = 32, nlayers, Grid)
            spectral_grid_gpu = SpectralGrid(; NF, truncation = 32, nlayers, Grid, architecture = SpeedyWeather.GPU)
            S_cpu = SpectralTransform(spectral_grid_cpu)
            # the kernels without bands of orders, whatever the default of the backend (the Legendre
            # transform in bands is tested in its own testset below)
            S_gpu = SpectralTransform(spectral_grid_gpu; legendre_bands = 0)
            cpu_arch = S_cpu.architecture
            nfreqs = S_cpu.nlons .÷ 2 .+ 1      # frequencies per ring the Fourier transform reads

            specs_cpu = rand(LowerTriangularArray{Complex{NF}}, spectral_grid_cpu.spectrum, nlayers)
            specs_gpu = on_architecture(S_gpu.architecture, specs_cpu)

            # INVERSE, spectral coefficients -> Fourier coefficients per ring
            g_north_cpu, g_south_cpu = zero(S_cpu.scratch_memory.north), zero(S_cpu.scratch_memory.south)
            g_north_gpu, g_south_gpu = S_gpu.scratch_memory.north, S_gpu.scratch_memory.south
            fill!(g_north_gpu, Complex{NF}(NaN))   # NaN is Float64; Metal has no Float64 → cast to the array eltype
            fill!(g_south_gpu, Complex{NF}(NaN))
            SpeedyTransforms._legendre!(g_north_cpu, g_south_cpu, specs_cpu, S_cpu.scratch_memory.column, S_cpu)
            SpeedyTransforms._legendre!(g_north_gpu, g_south_gpu, specs_gpu, S_gpu.scratch_memory.column, S_gpu)
            g_north_test = on_architecture(cpu_arch, g_north_gpu)
            g_south_test = on_architecture(cpu_arch, g_south_gpu)

            # only the frequencies the Fourier transform reads on a ring are defined, which
            # includes those past the Legendre truncation: the kernel has to zero those
            @test all(
                j -> g_north_cpu[1:nfreqs[j], 1:nlayers, j] ≈ g_north_test[1:nfreqs[j], 1:nlayers, j],
                eachindex(nfreqs)
            )
            @test all(
                j -> g_south_cpu[1:nfreqs[j], 1:nlayers, j] ≈ g_south_test[1:nfreqs[j], 1:nlayers, j],
                eachindex(nfreqs)
            )

            # FORWARD, Fourier coefficients per ring -> spectral coefficients
            field_cpu = rand(NF, spectral_grid_cpu.grid, nlayers)
            field_gpu = on_architecture(S_gpu.architecture, field_cpu)
            SpeedyTransforms._fourier!(
                S_cpu.scratch_memory.north, S_cpu.scratch_memory.south, field_cpu, S_cpu
            )
            SpeedyTransforms._fourier!(
                S_gpu.scratch_memory.north, S_gpu.scratch_memory.south, field_gpu, S_gpu
            )
            out_cpu = rand(LowerTriangularArray{Complex{NF}}, spectral_grid_cpu.spectrum, nlayers)
            out_gpu = on_architecture(S_gpu.architecture, out_cpu)      # dirty on purpose
            SpeedyTransforms._legendre!(
                out_cpu, S_cpu.scratch_memory.north, S_cpu.scratch_memory.south,
                S_cpu.scratch_memory.column, S_cpu
            )
            SpeedyTransforms._legendre!(
                out_gpu, S_gpu.scratch_memory.north, S_gpu.scratch_memory.south,
                S_gpu.scratch_memory.column, S_gpu
            )
            @test out_cpu ≈ on_architecture(cpu_arch, out_gpu) rtol = sqrt(eps(NF))
        end
    end

    # The rings contributing to an order do not always reach the equator. The coslat-dependent
    # Legendre shortcuts are not monotonic in latitude, so a ring closer to the equator can retain
    # fewer orders than one closer to the pole, and summing a whole band from the first
    # contributing ring down to the equator would pick up rings the transform has to skip. The
    # forward kernel therefore reads its rings from a table rather than assuming their extent.
    @testset "non-monotonic Legendre shortcut" begin
        NF, nlayers, LegendreShortcut = Float32, 2, SpeedyTransforms.LegendreShortcutLinCubCoslat
        spectral_grid_cpu = SpectralGrid(; NF, truncation = 32, nlayers, Grid = HEALPixGrid)
        spectral_grid_gpu = SpectralGrid(; NF, truncation = 32, nlayers, Grid = HEALPixGrid, architecture = SpeedyWeather.GPU)
        S_cpu = SpectralTransform(spectral_grid_cpu; LegendreShortcut)
        S_gpu = SpectralTransform(spectral_grid_gpu; LegendreShortcut, legendre_bands = 0)
        cpu_arch = S_cpu.architecture

        # guard: this really is the non-monotonic case the kernels have to cope with
        @test !issorted(S_cpu.mmax_truncation)

        specs_cpu = rand(LowerTriangularArray{Complex{NF}}, spectral_grid_cpu.spectrum, nlayers)
        specs_gpu = on_architecture(S_gpu.architecture, specs_cpu)

        field_cpu = transform(specs_cpu, S_cpu)
        field_gpu = transform(specs_gpu, S_gpu)
        @test field_cpu ≈ on_architecture(cpu_arch, field_gpu) rtol = sqrt(eps(NF))

        @test transform(field_cpu, S_cpu) ≈
            on_architecture(cpu_arch, transform(field_gpu, S_gpu)) rtol = sqrt(eps(NF))
    end
end

@testset "fourier_batched: compare forward pass to CPU" begin
    @testset for truncation in spectral_resolutions
        @testset for nlayers in nlayers_list
            @testset for Grid in grid_list
                @testset for NF in NFs
                    # Generate test data
                    S_cpu, S_gpu, grid_cpu, grid_gpu, spec_cpu, spec_gpu = get_test_data(
                        truncation = truncation, nlayers = nlayers, Grid = Grid, NF = NF, dft_bands = 0
                    )

                    cpu_arch = S_cpu.architecture
                    gpu_arch = S_gpu.architecture

                    # CPU forward transform
                    SpeedyTransforms._fourier_batched!(
                        S_cpu.scratch_memory.north,
                        S_cpu.scratch_memory.south,
                        grid_cpu,
                        S_cpu
                    )
                    # GPU forward transform
                    SpeedyTransforms._fourier_batched!(
                        S_gpu.scratch_memory.north,
                        S_gpu.scratch_memory.south,
                        grid_gpu,
                        S_gpu
                    )

                    # Convert GPU to CPU for comparison
                    grid_gpu_compare = on_architecture(cpu_arch, grid_gpu)

                    # NOTE: This is probably unnecessary, we can do a coarser
                    # check for broad comparison of equivalence
                    # for ij in eachindex(grid_cpu, grid_gpu_compare)
                    # @test grid_cpu[ij] ≈ grid_gpu_compare[ij]
                    # end
                    @test grid_cpu ≈ grid_gpu_compare
                end
            end
        end
    end
end

function test_fourier_batched_gpu_graphs_equivalence(ext, prefix)
    @testset "fourier_batched: $prefix Graphs equivalence and replay" begin
        # the GPU-Graphs backend wiring (CuArray/ROCArray-dispatched methods) lives in the
        # backend extension; only test it when that backend (and hence the extension) is
        # actually loaded, and when this backend's graphs-accelerated path is trusted enough to
        # test (`default_gpu_graphs` — the same
        # switch that governs the runtime default). To enable on AMDGPU (e.g. once run on trusted
        # hardware like LUMI), edit `SpeedyTransforms/ext/SpeedyTransformsAMDGPUExt.jl` and change
        # `default_gpu_graphs(::AMDGPU.ROCBackend) = false` to `= true`.
        if ext !== nothing && SpeedyTransforms.default_gpu_graphs(GPU())
            @testset for Grid in grid_list
                spectral_grid = SpectralGrid(; truncation = 32, nlayers = 8, Grid, architecture = GPU(), dealiasing = 3)
                field = rand(Float32, spectral_grid.grid, spectral_grid.nlayers)
                coeffs = rand(ComplexF32, spectral_grid.spectrum, spectral_grid.nlayers)

                # reference: generic (allocating) GPU path, graphs disabled on this transform
                # (both with FFTs, `dft_bands = 0`: the truncated DFT in bands of rings has no graphs)
                SpeedyTransforms.clear_fourier_graph_cache!()
                S_off = SpectralTransform(spectral_grid; gpu_graphs = false, dft_bands = 0)
                spec_off = transform(field, S_off)      # grid -> spectral
                grid_off = transform(coeffs, S_off)      # spectral -> grid

                # GPU-graphs path (explicitly enabled: default `gpu_graphs` is backend-dependent,
                # e.g. `false` on AMDGPU — see `default_gpu_graphs` — so don't rely on it here)
                SpeedyTransforms.clear_fourier_graph_cache!()
                S_on = SpectralTransform(spectral_grid; gpu_graphs = true, dft_bands = 0)
                spec_on = transform(field, S_on)
                grid_on = transform(coeffs, S_on)

                # graphs path must match the generic path (forward differs only at the level
                # of the non-deterministic atomic Legendre transform, hence the tolerance)
                @test Array(spec_on.data) ≈ Array(spec_off.data) rtol = sqrt(eps(Float32))
                @test Array(grid_on.data) ≈ Array(grid_off.data) rtol = sqrt(eps(Float32))

                # a graph was actually captured and cached
                @test !isempty(SpeedyTransforms.GRAPH_CACHES)

                # replaying into the same buffers across repeated calls stays correct
                spec_repeat = similar(spec_on)
                for _ in 1:3
                    transform!(spec_repeat, field, S_on)
                end
                @test Array(spec_repeat.data) ≈ Array(spec_off.data) rtol = sqrt(eps(Float32))

                SpeedyTransforms.clear_fourier_graph_cache!()
            end
        end
    end
    return ext !== nothing
end

CUDA_executed = test_fourier_batched_gpu_graphs_equivalence(Base.get_extension(SpeedyWeather.SpeedyTransforms, :SpeedyTransformsCUDAExt), "CUDA")
AMD_executed = test_fourier_batched_gpu_graphs_equivalence(Base.get_extension(SpeedyWeather.SpeedyTransforms, :SpeedyTransformsAMDGPUExt), "HIP")
Metal_executed = Base.get_extension(SpeedyWeather.SpeedyTransforms, :SpeedyTransformsMetalExt) !== nothing
@test count((CUDA_executed, AMD_executed, Metal_executed)) == 1 # exactly one GPU backend extension per machine

@testset "fourier_batched: compare backward pass to CPU" begin
    @testset for truncation in spectral_resolutions
        @testset for nlayers in nlayers_list
            @testset for Grid in grid_list
                @testset for NF in NFs
                    # Generate test data
                    S_cpu, S_gpu, grid_cpu, grid_gpu, spec_cpu, spec_gpu = get_test_data(
                        truncation = truncation, nlayers = nlayers, Grid = Grid, NF = NF, dft_bands = 0
                    )

                    cpu_arch = S_cpu.architecture
                    gpu_arch = S_gpu.architecture

                    # Use scratch memory to store mid-transform data, using the
                    # CPU legendre transform to generate the intermediate data
                    # NOTE: assumption of working Legendre transform
                    g_north_cpu = S_cpu.scratch_memory.north
                    g_south_cpu = S_cpu.scratch_memory.south
                    scratch = S_cpu.scratch_memory.column
                    SpeedyTransforms._legendre!(g_north_cpu, g_south_cpu, spec_cpu, scratch, S_cpu)
                    # Copy to GPU
                    g_north_gpu = on_architecture(gpu_arch, g_north_cpu)
                    g_south_gpu = on_architecture(gpu_arch, g_south_cpu)

                    # CPU inverse transform
                    SpeedyTransforms._fourier_batched!(
                        grid_cpu, g_north_cpu, g_south_cpu, S_cpu
                    )
                    # GPU inverse transform
                    SpeedyTransforms._fourier_batched!(
                        grid_gpu, g_north_gpu, g_south_gpu, S_gpu
                    )

                    # Copy back to CPU again for comparison
                    grid_gpu_compare = on_architecture(cpu_arch, grid_gpu)

                    # NOTE: again, not necessary to be so fine-grained here
                    # for ij in eachindex(grid_cpu, grid_gpu_compare)
                    #     @test grid_cpu[ij] ≈ grid_gpu_compare[ij]
                    # end
                    @test grid_cpu ≈ grid_gpu_compare
                end
            end
        end
    end
end


@testset "fourier_serial: compare forward pass to CPU" begin
    @testset for truncation in spectral_resolutions
        @testset for nlayers in nlayers_list
            @testset for Grid in grid_list
                @testset for NF in NFs
                    # Generate test data
                    S_cpu, S_gpu, grid_cpu, grid_gpu, spec_cpu, spec_gpu = get_test_data(
                        truncation = truncation, nlayers = nlayers, Grid = Grid, NF = NF, dft_bands = 0
                    )

                    gpu_arch = S_gpu.architecture
                    cpu_arch = S_cpu.architecture

                    # CPU forward transform
                    SpeedyTransforms._fourier_serial!(
                        S_cpu.scratch_memory.north,
                        S_cpu.scratch_memory.south,
                        grid_cpu,
                        S_cpu
                    )
                    # GPU forward transform
                    SpeedyTransforms._fourier_serial!(
                        S_gpu.scratch_memory.north,
                        S_gpu.scratch_memory.south,
                        grid_gpu,
                        S_gpu
                    )

                    # Convert GPU to CPU for comparison
                    grid_gpu_compare = on_architecture(cpu_arch, grid_gpu)

                    @test grid_cpu ≈ grid_gpu_compare
                end
            end
        end
    end
end

# NOTE: Currently failing due to problem with Float32 FFTW planning
# @testset "fourier_serial: compare backward pass to CPU" begin
#     @testset for truncation in spectral_resolutions
#         @testset for nlayers in nlayers_list
#             @testset for Grid in grid_list
#                 @testset for NF in (Float32, Float64)
#                     # Generate test data
#                     S_cpu, S_gpu, grid_cpu, grid_gpu, spec_cpu, spec_gpu = get_test_data(
#                         truncation=truncation, nlayers=nlayers, Grid=Grid, NF=NF
#                     )

#                     # Use scratch memory to store mid-transform data, using the
#                     # CPU legendre transform to generate the intermediate data
#                     # NOTE: assumption of working Legendre transform
#                     g_north_cpu = S_cpu.scratch_memory_north
#                     g_south_cpu = S_cpu.scratch_memory_south
#                     SpeedyTransforms._legendre!(g_north_cpu, g_south_cpu, spec_cpu, S_cpu)
#                     # Copy to GPU
#                     g_north_gpu = cu(g_north_cpu)
#                     g_south_gpu = cu(g_south_cpu);

#                     # CPU inverse transform
#                     SpeedyTransforms._fourier_serial!(
#                         grid_cpu, g_north_cpu, g_south_cpu, S_cpu
#                     )
#                     # GPU inverse transform
#                     SpeedyTransforms._fourier_serial!(
#                         grid_gpu, g_north_gpu, g_south_gpu, S_gpu
#                     )

#                     # Copy back to CPU again for comparison
#                     grid_gpu_compare = adapt(Array, grid_gpu)

#                     @test grid_cpu ≈ grid_gpu_compare
#                 end
#             end
#         end
#     end
# end

@testset "legendre: compare inverse transform to CPU" begin
    @testset for NF in NFs
        @testset for truncation in spectral_resolutions
            @testset for nlayers in nlayers_list
                @testset for Grid in grid_list
                    # Generate test data
                    S_cpu, S_gpu, grid_cpu, grid_gpu, spec_cpu, spec_gpu = get_test_data(
                        truncation = truncation, nlayers = nlayers, Grid = Grid, NF = NF
                    )

                    gpu_arch = S_gpu.architecture
                    cpu_arch = S_cpu.architecture

                    # CPU inverse transform
                    SpeedyTransforms._legendre!(
                        S_cpu.scratch_memory.north,
                        S_cpu.scratch_memory.south,
                        spec_cpu, S_cpu.scratch_memory.column, S_cpu
                    )
                    # GPU inverse transform
                    SpeedyTransforms._legendre!(
                        S_gpu.scratch_memory.north,
                        S_gpu.scratch_memory.south,
                        spec_gpu, S_gpu.scratch_memory.column, S_gpu
                    )

                    # Convert GPU to CPU for comparison, result is stored in the
                    # scratch memory. Only the first `nlayers` columns are filled by
                    # `_legendre!`; CPU and GPU scratch may differ in capacity (dim 2),
                    # so slice to the meaningful range.
                    result_gpu = on_architecture(cpu_arch, S_gpu.scratch_memory.north)
                    result_cpu = S_cpu.scratch_memory.north
                    @test result_cpu[:, 1:nlayers, :] ≈ result_gpu[:, 1:nlayers, :] rtol = sqrt(eps(Float32))   # GPU error tolerance always Float32

                    result_gpu = on_architecture(cpu_arch, S_gpu.scratch_memory.south)
                    result_cpu = S_cpu.scratch_memory.south
                    @test result_cpu[:, 1:nlayers, :] ≈ result_gpu[:, 1:nlayers, :] rtol = sqrt(eps(Float32))
                end
            end
        end
    end
end

@testset "legendre: compare forward transform to CPU" begin
    @testset for NF in NFs
        @testset for truncation in spectral_resolutions
            @testset for nlayers in nlayers_list
                @testset for Grid in grid_list
                    # Generate test data
                    S_cpu, S_gpu, grid_cpu, grid_gpu, spec_cpu, spec_gpu = get_test_data(
                        truncation = truncation, nlayers = nlayers, Grid = Grid, NF = NF
                    )

                    gpu_arch = S_gpu.architecture
                    cpu_arch = S_cpu.architecture

                    # Use scratch memory to store mid-transform data, using the
                    # CPU fourier transform to generate the intermediate data
                    f_north_cpu = S_cpu.scratch_memory.north
                    f_south_cpu = S_cpu.scratch_memory.south
                    SpeedyTransforms._fourier!(f_north_cpu, f_south_cpu, grid_cpu, S_cpu)
                    # Copy to GPU
                    f_north_gpu = on_architecture(gpu_arch, f_north_cpu)
                    f_south_gpu = on_architecture(gpu_arch, f_south_cpu)

                    # CPU inverse transform
                    SpeedyTransforms._legendre!(
                        spec_cpu,
                        f_north_cpu,
                        f_south_cpu,
                        S_cpu.scratch_memory.column,
                        S_cpu
                    )
                    # GPU inverse transform
                    SpeedyTransforms._legendre!(
                        spec_gpu,
                        f_north_gpu,
                        f_south_gpu,
                        S_gpu.scratch_memory.column,
                        S_gpu
                    )

                    # Convert GPU to CPU for comparison, result is stored spec
                    result_gpu = on_architecture(cpu_arch, spec_gpu)
                    result_cpu = spec_cpu
                    @test result_cpu ≈ result_gpu rtol = sqrt(eps(Float32))   # GPU error tolerance always Float32
                end
            end
        end
    end
end

@testset "Lazy batched FFT planning on GPU" begin
    # FFT plans bake the batch dim K into the plan, but which K a model emits follows from the
    # model type, not from `nlayers` alone, so `transform_batch` cannot generally list them all
    # at `SpectralGrid` construction. On GPU a missing K (K=1 included, where the serial path is
    # neither batched nor GPU-graph captured) is therefore planned on first use. Verify that the
    # plan appears and that the result is identical to the serial path it replaces. With FFTs
    # (`dft_bands = 0`): the truncated DFT in bands of rings has no plans.
    architecture = GPU()
    NF = Float32

    @testset for K in (1, 3)
        spectral_grid = SpectralGrid(; truncation = 21, nlayers = max(K, 2), architecture)
        S = SpectralTransform(spectral_grid; transform_batch = Int[1, 2], dft_bands = 0)
        @test !haskey(S.rfft_plans_batched, K)          # not pre-planned

        coeffs = rand(Complex{NF}, spectral_grid.spectrum, K)
        field_serial = zeros(NF, spectral_grid.grid, K)
        coeffs_serial = zeros(Complex{NF}, spectral_grid.spectrum, K)

        # reference: the serial (per-ring, per-layer) path, called explicitly
        SpeedyTransforms._legendre!(
            S.scratch_memory.north, S.scratch_memory.south, coeffs, S.scratch_memory.column, S;
            unscale_coslat = false,
        )
        SpeedyTransforms._fourier_serial!(field_serial, S.scratch_memory.north, S.scratch_memory.south, S)
        SpeedyTransforms._fourier_serial!(S.scratch_memory.north, S.scratch_memory.south, field_serial, S)
        SpeedyTransforms._legendre!(coeffs_serial, S.scratch_memory.north, S.scratch_memory.south, S.scratch_memory.column, S)

        # `transform!` now plans K on the fly and takes the batched path
        field = zeros(NF, spectral_grid.grid, K)
        coeffs_back = zeros(Complex{NF}, spectral_grid.spectrum, K)
        transform!(field, coeffs, S)
        transform!(coeffs_back, field, S)

        @test haskey(S.rfft_plans_batched, K)           # planned on first use
        @test haskey(S.brfft_plans_batched, K)
        # batched path vs the serial path it replaces. `Array(...)` moves to the host: comparing
        # the GPU wrappers directly falls back to scalar indexing, which errors. `≈` rather than
        # `==` as the batched and serial K=1 plans need not agree to the last bit.
        @test Array(field.data) ≈ Array(field_serial.data)
        @test Array(coeffs_back.data) ≈ Array(coeffs_serial.data)

        # cached: a second call reuses the plan rather than planning again
        plans = S.rfft_plans_batched[K]
        transform!(field, coeffs, S)
        @test S.rfft_plans_batched[K] === plans
    end

    # K beyond the scratch memory capacity cannot use the batched path and stays serial
    spectral_grid = SpectralGrid(truncation = 21, nlayers = 2, architecture = architecture)
    S = SpectralTransform(spectral_grid; dft_bands = 0)
    @test SpeedyTransforms.ensure_batched_plans!(S, S.nlayers + 1) == false
    @test !haskey(S.rfft_plans_batched, S.nlayers + 1)
end

# The Fourier transform as truncated DFT in bands of latitude rings: one batched matrix product per band and
# direction (`NNlib.batched_mul!`, the batched product of the backend) with kernels around it, in place of
# the FFTs of the rings, see SpeedyTransforms/src/fourier_bands.jl. The same transform as on the CPU and as
# with FFTs on the device. Not with AMDGPU, where it is off by default: its batched products are wrong for
# the bands beyond the first, see SpeedyTransformsAMDGPUExt.
on_amdgpu = !isnothing(Base.get_extension(SpeedyWeather.SpeedyTransforms, :SpeedyTransformsAMDGPUExt))
on_amdgpu || @testset "Fourier transform as truncated DFT in bands of rings" begin
    NF, truncation, nlayers = Float32, 32, 4
    rtol = 100 * eps(NF)
    cpu_arch = SpeedyWeather.CPU()

    # also on a grid with a ring on the Equator, which is transformed once
    @testset for Grid in (grid_list..., HEALPixGrid), dft_bands in (1, 3)
        spectral_grid_cpu = SpectralGrid(; NF, truncation, nlayers, Grid, dealiasing = 3)
        spectral_grid_gpu = SpectralGrid(; NF, truncation, nlayers, Grid, architecture = SpeedyWeather.GPU, dealiasing = 3)
        # the references: FFTs and the Legendre transform without bands, whatever the defaults are
        S_cpu = SpectralTransform(spectral_grid_cpu; dft_bands = 0, legendre_bands = 0)
        S_fft = SpectralTransform(spectral_grid_gpu; dft_bands = 0, legendre_bands = 0)
        S = SpectralTransform(spectral_grid_gpu; dft_bands)
        gpu_arch = S.architecture

        # matrices, index tables and scratch memory on the device, no batched FFT plans
        (; bands, matrices, workspace) = S.dft_bands
        @test S.dft_bands isa SpeedyTransforms.FourierBands
        @test length(bands) <= dft_bands
        @test all(W -> architecture(W) isa SpeedyWeather.GPU, matrices)
        @test architecture(workspace.quads) isa SpeedyWeather.GPU
        @test isempty(S.rfft_plans_batched) && isempty(S.brfft_plans_batched)
        @test isnothing(S_fft.dft_bands)

        # also for fewer layers than the transform was created for
        for K in (nlayers, nlayers - 1)
            coeffs_cpu = rand(LowerTriangularArray{Complex{NF}}, spectral_grid_cpu.spectrum, K)
            field_cpu = rand(NF, spectral_grid_cpu.grid, K)
            coeffs, field = on_architecture(gpu_arch, coeffs_cpu), on_architecture(gpu_arch, field_cpu)

            # scratch memory that is read before it is written would show up as NaN
            scratches = (S.scratch_memory.north, S.scratch_memory.south, workspace.quads, workspace.orders)
            for scratch in scratches
                fill!(scratch, eltype(scratch)(NaN))     # of the eltype: no Float64 on Metal
            end
            field_bands = on_architecture(cpu_arch, transform(coeffs, S).data)
            @test field_bands ≈ transform(coeffs_cpu, S_cpu).data rtol = rtol
            @test field_bands ≈ on_architecture(cpu_arch, transform(coeffs, S_fft).data) rtol = rtol

            for scratch in scratches
                fill!(scratch, eltype(scratch)(NaN))
            end
            coeffs_bands = on_architecture(cpu_arch, transform(field, S).data)
            @test coeffs_bands ≈ transform(field_cpu, S_cpu).data rtol = rtol
            @test coeffs_bands ≈ on_architecture(cpu_arch, transform(field, S_fft).data) rtol = rtol
        end

        # no batched FFT plans were made on the way
        @test isempty(S.rfft_plans_batched)
    end

    # the Fourier stage alone, also accumulating onto the field as the adjoint of the transform does
    @testset "Fourier stage, accumulating" begin
        spectral_grid_cpu = SpectralGrid(; NF, truncation, nlayers)
        spectral_grid_gpu = SpectralGrid(; NF, truncation, nlayers, architecture = SpeedyWeather.GPU)
        S_fft = SpectralTransform(spectral_grid_gpu; dft_bands = 0, legendre_bands = 0)
        S = SpectralTransform(spectral_grid_gpu; dft_bands = 2)
        coeffs = on_architecture(S.architecture, rand(LowerTriangularArray{Complex{NF}}, spectral_grid_cpu.spectrum, nlayers))
        field_reference = transform(coeffs, S_fft)

        # the Legendre-transformed coefficients of the FFT transform as input of both Fourier stages
        (; north, south) = S_fft.scratch_memory
        field = on_architecture(S.architecture, zeros(NF, spectral_grid_cpu.grid, nlayers))
        SpeedyTransforms._fourier!(field, north, south, S)
        @test on_architecture(cpu_arch, field.data) ≈ on_architecture(cpu_arch, field_reference.data) rtol = rtol
        SpeedyTransforms._fourier!(field, north, south, S; add = true)
        @test on_architecture(cpu_arch, field.data) ≈ 2 * on_architecture(cpu_arch, field_reference.data) rtol = rtol
    end

    # by default a truncated DFT up to T1024 on every GPU backend (measured to be faster than FFTs with CUDA)
    @testset "default number of bands" begin
        (; default_dft_bands, default_bands, GPU_DFT_BANDS_MAX_TRUNCATION) = SpeedyTransforms
        gpu_arch = SpeedyWeather.GPU()
        for truncation in (32, 128, GPU_DFT_BANDS_MAX_TRUNCATION, 2GPU_DFT_BANDS_MAX_TRUNCATION)
            spectral_grid = SpectralGrid(; truncation, architecture = gpu_arch)
            (; spectrum, grid) = spectral_grid
            bands = truncation <= GPU_DFT_BANDS_MAX_TRUNCATION ? default_bands(spectrum) : 0
            @test default_dft_bands(gpu_arch, spectrum, grid) == bands
        end
        S = SpectralTransform(SpectralGrid(; NF, truncation, nlayers, architecture = SpeedyWeather.GPU))
        @test S.dft_bands isa SpeedyTransforms.FourierBands
    end

    # on views into a larger array, as the variables of a model are views into their fused parent
    @testset "views into a larger array" begin
        spectral_grid = SpectralGrid(; NF, truncation, nlayers, architecture = SpeedyWeather.GPU)
        S_fft = SpectralTransform(spectral_grid; dft_bands = 0, legendre_bands = 0)
        S = SpectralTransform(spectral_grid; dft_bands = 3)
        layers = (nlayers + 1):(2nlayers)

        coeffs_parent = rand(Complex{NF}, on_architecture(cpu_arch, spectral_grid.spectrum), 3nlayers)
        coeffs_parent = on_architecture(S.architecture, coeffs_parent)
        coeffs = LowerTriangularArray(view(coeffs_parent.data, :, layers), spectral_grid.spectrum)
        field_parent = on_architecture(S.architecture, zeros(NF, on_architecture(cpu_arch, spectral_grid.grid), 3nlayers))
        field = Field(view(field_parent.data, :, layers), spectral_grid.grid)

        transform!(field, coeffs, S)
        reference = transform(coeffs, S_fft)
        @test on_architecture(cpu_arch, field.data) ≈ on_architecture(cpu_arch, reference.data) rtol = rtol
        @test all(iszero, on_architecture(cpu_arch, field_parent.data)[:, 1:nlayers])      # only the view is written
        @test all(iszero, on_architecture(cpu_arch, field_parent.data)[:, (2nlayers + 1):end])

        coeffs_back_parent = on_architecture(S.architecture, zeros(Complex{NF}, on_architecture(cpu_arch, spectral_grid.spectrum), 3nlayers))
        coeffs_back = LowerTriangularArray(view(coeffs_back_parent.data, :, layers), spectral_grid.spectrum)
        transform!(coeffs_back, field, S)
        @test on_architecture(cpu_arch, coeffs_back.data) ≈ on_architecture(cpu_arch, transform(reference, S_fft).data) rtol = rtol
        @test all(iszero, on_architecture(cpu_arch, coeffs_back_parent.data)[:, 1:nlayers])
    end
end

# The Legendre transform in bands of orders: one batched matrix product per band and direction
# (`NNlib.batched_mul!`, the batched product of the backend) with kernels around it, see
# SpeedyTransforms/src/legendre_bands.jl. The same transform as on the CPU and as with the kernels without
# bands on the device. Not with AMDGPU (`on_amdgpu` above), where it is off by default: its batched products
# are wrong for the bands beyond the first, see SpeedyTransformsAMDGPUExt.
on_amdgpu || @testset "Legendre transform in bands of orders" begin
    NF, truncation, nlayers = Float32, 32, 4
    rtol = 100 * eps(NF)
    cpu_arch = SpeedyWeather.CPU()

    @testset for Grid in grid_list, legendre_bands in (1, 3)
        spectral_grid_cpu = SpectralGrid(; NF, truncation, nlayers, Grid, dealiasing = 3)
        spectral_grid_gpu = SpectralGrid(; NF, truncation, nlayers, Grid, architecture = SpeedyWeather.GPU, dealiasing = 3)
        # the references: FFTs and the Legendre transform without bands, whatever the defaults are
        S_cpu = SpectralTransform(spectral_grid_cpu; dft_bands = 0, legendre_bands = 0)
        S_kernels = SpectralTransform(spectral_grid_gpu; dft_bands = 0, legendre_bands = 0)
        S = SpectralTransform(spectral_grid_gpu; legendre_bands)
        gpu_arch = S.architecture

        # the matrices of the bands replace the two copies of the polynomials on the device
        (; bands, polynomials, workspace) = S.legendre_bands
        @test length(bands) == legendre_bands
        @test all(P -> architecture(P) isa SpeedyWeather.GPU, polynomials)
        @test size(S.legendre_polynomials.data, 2) == length(S.legendre_polynomials_transposed) == 0

        # also for fewer layers than the transform was created for
        for K in (nlayers, nlayers - 1)
            coeffs_cpu = rand(LowerTriangularArray{Complex{NF}}, spectral_grid_cpu.spectrum, K)
            field_cpu = rand(NF, spectral_grid_cpu.grid, K)
            coeffs, field = on_architecture(gpu_arch, coeffs_cpu), on_architecture(gpu_arch, field_cpu)

            for unscale_coslat in (false, true)
                # scratch memory that is read before it is written would show up as NaN
                for scratch in (S.scratch_memory.north, S.scratch_memory.south, workspace.operands, workspace.results)
                    fill!(scratch, eltype(scratch)(NaN))     # of the eltype: no Float64 on Metal
                end
                field_bands = on_architecture(cpu_arch, transform(coeffs, S; unscale_coslat).data)
                @test field_bands ≈ transform(coeffs_cpu, S_cpu; unscale_coslat).data rtol = rtol
                @test field_bands ≈ on_architecture(cpu_arch, transform(coeffs, S_kernels; unscale_coslat).data) rtol = rtol
            end

            for scratch in (S.scratch_memory.north, S.scratch_memory.south, workspace.operands, workspace.results)
                fill!(scratch, eltype(scratch)(NaN))     # of the eltype: no Float64 on Metal
            end
            coeffs_bands = on_architecture(cpu_arch, transform(field, S).data)
            @test coeffs_bands ≈ transform(field_cpu, S_cpu).data rtol = rtol
            @test coeffs_bands ≈ on_architecture(cpu_arch, transform(field, S_kernels).data) rtol = rtol
        end
    end

    # A ring closer to the Equator can have fewer orders than one closer to the pole (see "non-monotonic
    # Legendre shortcut" above): the matrices of a band are zero for the orders a ring doesn't have, and the
    # kernels around the products write zeros for them
    @testset "non-monotonic Legendre shortcut" begin
        LegendreShortcut = SpeedyTransforms.LegendreShortcutLinCubCoslat
        spectral_grid_cpu = SpectralGrid(; NF, truncation, nlayers, Grid = HEALPixGrid)
        spectral_grid_gpu = SpectralGrid(; NF, truncation, nlayers, Grid = HEALPixGrid, architecture = SpeedyWeather.GPU)
        S_cpu = SpectralTransform(spectral_grid_cpu; LegendreShortcut, dft_bands = 0, legendre_bands = 0)
        S = SpectralTransform(spectral_grid_gpu; LegendreShortcut, legendre_bands = 3)
        @test !issorted(S_cpu.mmax_truncation)

        coeffs_cpu = rand(LowerTriangularArray{Complex{NF}}, spectral_grid_cpu.spectrum, nlayers)
        field_cpu = transform(coeffs_cpu, S_cpu)
        field = transform(on_architecture(S.architecture, coeffs_cpu), S)
        @test on_architecture(cpu_arch, field.data) ≈ field_cpu.data rtol = rtol
        @test on_architecture(cpu_arch, transform(field, S).data) ≈ transform(field_cpu, S_cpu).data rtol = rtol
    end

    # by default in bands of orders from T128 on, on every GPU backend (measured to be faster with CUDA and Metal)
    @testset "default number of bands" begin
        (; default_legendre_bands, default_bands, GPU_BANDS_MIN_TRUNCATION) = SpeedyTransforms
        gpu_arch = SpeedyWeather.GPU()
        for truncation in (32, GPU_BANDS_MIN_TRUNCATION, 256, 1024)
            spectrum = Spectrum(; truncation, architecture = gpu_arch)
            bands = truncation >= GPU_BANDS_MIN_TRUNCATION ? default_bands(spectrum) : 0
            @test default_legendre_bands(gpu_arch, spectrum) == bands
        end
        @test default_legendre_bands(gpu_arch, Spectrum(; truncation = 256, architecture = gpu_arch)) == 4
        S = SpectralTransform(SpectralGrid(; NF, truncation, nlayers, architecture = SpeedyWeather.GPU))
        @test isnothing(S.legendre_bands)       # at T32
    end

    # on views into a larger array, as the variables of a model are views into their fused parent
    @testset "views into a larger array" begin
        spectral_grid = SpectralGrid(; NF, truncation, nlayers, architecture = SpeedyWeather.GPU)
        S_kernels = SpectralTransform(spectral_grid; dft_bands = 0, legendre_bands = 0)
        S = SpectralTransform(spectral_grid; legendre_bands = 3)
        layers = (nlayers + 1):(2nlayers)

        coeffs_parent = rand(Complex{NF}, on_architecture(cpu_arch, spectral_grid.spectrum), 3nlayers)
        coeffs_parent = on_architecture(S.architecture, coeffs_parent)
        coeffs = LowerTriangularArray(view(coeffs_parent.data, :, layers), spectral_grid.spectrum)
        field_parent = on_architecture(S.architecture, zeros(NF, on_architecture(cpu_arch, spectral_grid.grid), 3nlayers))
        field = Field(view(field_parent.data, :, layers), spectral_grid.grid)

        transform!(field, coeffs, S)
        reference = transform(coeffs, S_kernels)
        @test on_architecture(cpu_arch, field.data) ≈ on_architecture(cpu_arch, reference.data) rtol = rtol
        @test all(iszero, on_architecture(cpu_arch, field_parent.data)[:, 1:nlayers])      # only the view is written

        coeffs_back_parent = on_architecture(S.architecture, zeros(Complex{NF}, on_architecture(cpu_arch, spectral_grid.spectrum), 3nlayers))
        coeffs_back = LowerTriangularArray(view(coeffs_back_parent.data, :, layers), spectral_grid.spectrum)
        transform!(coeffs_back, field, S)
        @test on_architecture(cpu_arch, coeffs_back.data) ≈ on_architecture(cpu_arch, transform(reference, S_kernels).data) rtol = rtol
        @test all(iszero, on_architecture(cpu_arch, coeffs_back_parent.data)[:, 1:nlayers])
    end
end
