# Regression guard for reverse-mode gradients through the tendency reset: `reset_tendencies!` zeroes every
# tendency with `fill!(get_step(tendency, …), 0)` before the tendencies are accumulated. When the view
# returned by `get_step` came from a non-inlined constructor call, Enzyme skipped that `fill!` in the reverse
# pass, so the gradient leaked through to the overwritten tendency (wrong gradients of `time_step!`).
function reset_and_accumulate!(out, tendency, x)
    fill!(get_step(tendency, 1), 0)
    tendency .+= x
    out .= tendency
    return nothing
end

@testset "Enzyme: reset a tendency via get_step, then accumulate" begin
    spectrum = Spectrum(truncation = 10)
    grid = HEALPixGrid(6)
    (; LM, LMZ, XY, XYZ) = ArrayDimensions
    cases = (
        (ComplexF32, spectrum, LM(), ()), (ComplexF32, spectrum, LMZ(), (2,)),
        (Float32, grid, XY(), ()), (Float32, grid, XYZ(), (2,)),
    )
    @testset "$(nameof(typeof(dims)))" for (NF, space, dims, nlayers) in cases
        tendency = rand(NF, space, dims, nlayers...)
        x = rand(NF, space, dims, nlayers...)
        out = zero(x)
        dtendency, dx = zero(tendency), zero(x)
        dout = fill!(similar(out), 1)
        autodiff(
            Reverse, reset_and_accumulate!, Const,
            Duplicated(out, dout), Duplicated(tendency, dtendency), Duplicated(x, dx)
        )
        # out = 0 + x: the old tendency is overwritten, so its gradient vanishes, and d(out)/dx = 1
        @test all(iszero, dtendency)
        @test all(isone, dx)
    end
end
