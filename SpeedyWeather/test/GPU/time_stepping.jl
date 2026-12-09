import SpeedyWeather: on_architecture, GPU, get_step
import SpeedyWeather.ArrayDimensions: XYZT

# device memory allocated by `f()`, with the backends that count it (CUDA, Metal), otherwise `nothing`
function device_allocated(f)
    gpu_backend === :CUDA && return @eval CUDA.@allocated $f()
    gpu_backend === :Metal && return @eval Metal.@allocated $f()
    return nothing
end

@testset "Leapfrog: moving a grid variable back doesn't allocate on GPU" begin
    # broadcasting from one step to the other first copied the source: contiguous views of a GPU array
    # share its allocation so they might alias, that copy allocated the size of a step every time step
    arch = GPU()
    var = on_architecture(arch, rand(Float32, FullGaussianGrid(6, arch), XYZT(), 4, 2))
    current_step = Array(get_step(var, 2).data)

    SpeedyWeather.copy_step_back!(var, false)       # leaves the previous step unchanged
    @test Array(get_step(var, 1).data) != current_step
    SpeedyWeather.copy_step_back!(var, true)        # copies the current to the previous step
    @test Array(get_step(var, 1).data) == current_step
    @test Array(get_step(var, 2).data) == current_step

    bytes = device_allocated(() -> SpeedyWeather.copy_step_back!(var, true))
    isnothing(bytes) || @test bytes == 0
end
