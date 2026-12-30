using SpeedyWeather
using Adapt
using Test
using KernelAbstractions

function load_gpu_package()
    gpu_backend = nothing
    try
        @eval using AMDGPU
        gpu_backend = :AMDGPU
    catch
    end
    if gpu_backend === nothing
        try
            @eval using CUDA
            gpu_backend = :CUDA
        catch
        end
    end
    if gpu_backend === nothing
        try
            @eval using Metal
            gpu_backend = :Metal
        catch
        end
    end
    if gpu_backend === nothing
        throw(ErrorException("No compatible GPU backend found. Neither CUDA, AMDGPU, nor Metal is available. Please ensure that a supported GPU and the corresponding Julia package are installed."))
    end
    return gpu_backend
end

gpu_backend = load_gpu_package()

# KERNEL LAUNCHING AND UTILS
include("kernels_GPU.jl")

# BROADCASTING
include("broadcasting.jl")

# TIME STEPPING
include("time_stepping.jl")

# SPECTRAL TRANSFORMS
include("spectral_transform.jl")

# INTERPOLATION OF RINGGRIDS
include("interpolate.jl")

# 3D INTERPOLATION AND PARTICLE ADVECTION
include("particle_advection_3d.jl")

# SET FUNCTIONS, GPU SPECIFIC
include("set.jl")

# VERTICAL, GPU SPECIFIC
include("vertical_integration.jl")

# FULL MODELS
include("barotropic.jl")
include("shallowwater.jl")
include("primitive_wet.jl")
include("simple_spectral_radiation.jl")
include("ocean_heat_transport.jl")

# COPY! AND DEEPCOPY OF THE VARIABLES, CPU <-> GPU, FUSED VARIABLES REMAIN VIEWS OF THEIR PARENTS
include("copy_variables.jl")

# OUTPUT WRITERS, INTERPOLATION ON GPU
include("output.jl")

include("gpu_graphs_shared.jl")

if gpu_backend === :CUDA

    include("CUDA/architecture.jl")

    # CUDA-GRAPHS ACCELERATED FOURIER TRANSFORM (CUDA-only feature)
    include("cuda_graphs.jl")

    # REACTANT ON GPU (currently only tested with CUDA)
    include("reactant.jl")

elseif gpu_backend === :AMDGPU

    include("AMDGPU/architecture.jl")

    # HIP-GRAPHS ACCELERATED FOURIER TRANSFORM (AMDGPU-only feature)
    include("hip_graphs.jl")

elseif gpu_backend === :Metal
    include("MetalGPU/metal.jl")

    # REACTANT ON GPU: not yet, Reactant has no Metal backend (the jax-metal plugin is disabled,
    # Reactant.jl#1967), include reactant.jl here once https://github.com/EnzymeAD/Reactant.jl/pull/2489 is in
end
