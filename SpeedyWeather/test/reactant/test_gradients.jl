# curl!, divergence! (all combinations of flipsign, add and radius), UV_from_vordiv!, UV_from_vor! and ∇! in one
# program, on Reactant array operations (SpeedyTransformsReactantExt), on the CPU kernels
const GRADIENT_OPTIONS = Tuple(
    (; is_curl, flipsign, add, radius)
        for is_curl in (false, true) for flipsign in (false, true) for add in (false, true) for radius in (nothing, 2)
)

function all_gradients!(results, U, V, dpdx, dpdy, u, v, S)
    for (result, (; is_curl, flipsign, add, radius)) in zip(results, GRADIENT_OPTIONS)
        operator! = is_curl ? SpeedyWeather.SpeedyTransforms.curl! : SpeedyWeather.SpeedyTransforms.divergence!
        operator!(result, u, v, S; flipsign, add, radius)
    end
    SpeedyWeather.SpeedyTransforms.UV_from_vordiv!(U[1], V[1], u, v, S)
    SpeedyWeather.SpeedyTransforms.UV_from_vor!(U[2], V[2], u, S)
    SpeedyWeather.SpeedyTransforms.∇!(dpdx, dpdy, u, S)
    return nothing
end

@testset "Spectral gradients on Reactant" begin
    arch = ReactantDevice()
    to_reactant(x) = SpeedyWeather.on_architecture(arch, x)
    to_cpu(x) = Array(x.data)

    @testset "against the CPU, nlayers = $nlayers" for nlayers in (0, 3)       # 0: 1-D arrays
        S = SpectralTransform(SpectralGrid(; architecture = arch, truncation = TRUNCATION, nlayers = max(nlayers, 1)))
        S_cpu = SpectralTransform(SpectralGrid(; truncation = TRUNCATION, nlayers = max(nlayers, 1)))
        layers = nlayers == 0 ? () : (nlayers,)
        u_cpu, v_cpu, out_cpu = (randn(ComplexF32, S_cpu.spectrum, layers...) for _ in 1:3)
        u, v = to_reactant(u_cpu), to_reactant(v_cpu)

        results_cpu = Tuple(copy(out_cpu) for _ in GRADIENT_OPTIONS)
        U_cpu, V_cpu = (zero(u_cpu), zero(u_cpu)), (zero(u_cpu), zero(u_cpu))
        dpdx_cpu, dpdy_cpu = zero(u_cpu), zero(u_cpu)
        all_gradients!(results_cpu, U_cpu, V_cpu, dpdx_cpu, dpdy_cpu, u_cpu, v_cpu, S_cpu)

        # within compilation: all operators in one program
        results = Tuple(to_reactant(copy(out_cpu)) for _ in GRADIENT_OPTIONS)
        U, V = (to_reactant(zero(u_cpu)), to_reactant(zero(u_cpu))), (to_reactant(zero(u_cpu)), to_reactant(zero(u_cpu)))
        dpdx, dpdy = to_reactant(zero(u_cpu)), to_reactant(zero(u_cpu))
        @jit all_gradients!(results, U, V, dpdx, dpdy, u, v, S)

        for (result, result_cpu, options) in zip(results, results_cpu, GRADIENT_OPTIONS)
            @test to_cpu(result) ≈ result_cpu.data
        end
        @test all(all(iszero, reshape(to_cpu(result), size(result, 1), :)[end, :]) for result in results)  # last element
        for i in 1:2
            @test to_cpu(U[i]) ≈ U_cpu[i].data
            @test to_cpu(V[i]) ≈ V_cpu[i].data
        end
        @test to_cpu(dpdx) ≈ dpdx_cpu.data
        @test to_cpu(dpdy) ≈ dpdy_cpu.data

        # outside of compilation (compiled on the fly with `@maybe_jit`)
        if nlayers > 0
            div = to_reactant(copy(out_cpu))
            SpeedyWeather.SpeedyTransforms.divergence!(div, u, v, S; add = true)
            @test to_cpu(div) ≈ results_cpu[findfirst(o -> !o.is_curl && !o.flipsign && o.add && isnothing(o.radius), GRADIENT_OPTIONS)].data
            U1, V1 = to_reactant(zero(u_cpu)), to_reactant(zero(u_cpu))
            SpeedyWeather.SpeedyTransforms.UV_from_vordiv!(U1, V1, u, v, S)
            @test to_cpu(U1) ≈ U_cpu[1].data
            @test to_cpu(V1) ≈ V_cpu[1].data
            SpeedyWeather.SpeedyTransforms.UV_from_vor!(U1, V1, u, S)
            @test to_cpu(U1) ≈ U_cpu[2].data
            @test to_cpu(V1) ≈ V_cpu[2].data
            dpdx1, dpdy1 = SpeedyWeather.SpeedyTransforms.∇(u, S)
            @test to_cpu(dpdy1) ≈ dpdy_cpu.data
        end

        # the neighbours lm ± 1 are slices of the data, not element-wise gathers (slow on GPUs)
        if nlayers > 0
            hlo = string(@code_hlo compile_options = SpeedyWeather.reactant_compile_options() all_gradients!(results, U, V, dpdx, dpdy, u, v, S))
            @test !occursin("stablehlo.gather", hlo)
        end
    end
end
