@testset "Ring weights: positive and exact for even degrees" begin
    sizes = (8, 16, 32, 64, 128, 256, 512)
    # also sizes for which LAPACK's default SVD of the system fails
    @testset for (Grid, nlat_halfs) in ((HEALPixGrid, (sizes..., 248)), (OctaHEALPixGrid, (sizes..., 153)))
        @testset for nlat_half in nlat_halfs
            degree = RingGrids.default_ring_weights_degree(Grid, nlat_half)
            w = RingGrids.ring_weights(Grid, nlat_half)
            z = cos.(RingGrids.get_colat(Grid, nlat_half))

            @test length(w) == RingGrids.get_nlat(Grid, nlat_half)
            @test all(>(0), w)
            @test sum(w) ≈ 2
            @test w == reverse(w)

            # Legendre polynomials via the three-term recurrence, ∫P_l dx = 2 for l = 0, else 0
            p_previous, p = zero(z), one.(z)
            max_error = 0.0
            for l in 0:degree
                iseven(l) && (max_error = max(max_error, abs(sum(w .* p) - (l == 0 ? 2 : 0))))
                p_previous, p = p, ((2l + 1) .* z .* p .- l .* p_previous) ./ (l + 1)
            end
            @test max_error < 1.0e-12
        end
        @test_throws ArgumentError RingGrids.ring_weights(Grid, 24; degree = 48)
    end
    @test_throws ArgumentError RingGrids.ring_weights(FullGaussianGrid, 24)
    @test_throws ArgumentError RingGrids.ring_weights(FullGaussianGrid, 24; degree = 2)
end
