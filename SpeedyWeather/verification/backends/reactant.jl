# Reactant methods for the verification scripts, included only after `using Reactant` (the `@compile`
# macro must be resolvable when this file is parsed). Listed in the `include` field of the Reactant
# variants.

# For `run_transform.jl`: the two directions of the spectral transform compiled, as the model runs
# them on Reactant (inside its compiled time step). Each direction is its own program, so that the
# one-way differences to the CPU can be measured; the round trip calls them one after the other.
# Compiled once per truncation and batch size for buffers like `field` and `coeffs`.
function transform_functions(::SpeedyWeather.ReactantDevice, S, field, coeffs)
    compile_time = @elapsed begin
        to_grid! = @compile compile_options = SpeedyWeather.reactant_compile_options() spectral_to_grid!(field, coeffs, S)
        to_spectral! = @compile compile_options = SpeedyWeather.reactant_compile_options() grid_to_spectral!(coeffs, field, S)
    end
    return (; to_grid!, to_spectral!, compile_time)
end
