import SpeedyWeather: on_architecture, GPU

@testset "Field broadcasting against bare GPU arrays" begin

    # regression test for Field .* Adjoint(CuVector)/CuVector broadcasting on GPU (#TODO PR number):
    # combining a Field's FieldGPUStyle with a bare GPU array's AbstractGPUArrayStyle used to
    # fall back to Broadcast.Unknown(), silently triggering scalar indexing on the GPU array
    arch = SpeedyWeather.GPU()
    grid = FullGaussianGrid(6, arch)
    nlayers = 4

    field = on_architecture(arch, rand(Float32, grid, nlayers))
    tendency = on_architecture(arch, zeros(Float32, grid, nlayers))
    coefs = on_architecture(arch, rand(Float32, nlayers))

    @testset "Field .* Adjoint(vector)" begin
        @test_nowarn @. tendency -= coefs' * field
    end

    @testset "Field .* vector (reshaped)" begin
        coefs_r = reshape(coefs, 1, :)
        @test_nowarn @. tendency -= coefs_r * field
    end

    @testset "Field (3D) .* Field (2D, different N, same grid)" begin
        field_2D = on_architecture(arch, rand(Float32, grid))
        @test_nowarn @. tendency -= field_2D * field
    end
end

@testset "Time step views of the same parent don't alias on GPU" begin
    # broadcasting between two steps (e.g. copy_step_back!) must not make a defensive copy
    # of the source, which on GPU allocated the size of the step on every time step
    arch = SpeedyWeather.GPU()

    field = on_architecture(arch, rand(Float32, FullGaussianGrid(6, arch), 4, 2))
    field1 = RingGrids.field_view(field, :, :, 1)
    field2 = RingGrids.field_view(field, :, :, 2)
    @test Base.mightalias(field1, field)
    @test !Base.mightalias(field1, field2)
    field1 .= ifelse.(true, field2, field1)
    @test Array(field1.data) == Array(field2.data)

    L = on_architecture(arch, rand(LowerTriangularArray{ComplexF32}, 6, 6, 4, 2))
    L1 = LowerTriangularArrays.lta_view(L, :, :, 1)
    L2 = LowerTriangularArrays.lta_view(L, :, :, 2)
    @test Base.mightalias(L1, L)
    @test !Base.mightalias(L1, L2)
    L1 .= ifelse.(true, L2, L1)
    @test Array(L1.data) == Array(L2.data)
end
