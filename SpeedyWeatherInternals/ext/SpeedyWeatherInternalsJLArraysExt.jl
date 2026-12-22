module SpeedyWeatherInternalsJLArraysExt

using JLArrays
import SpeedyWeatherInternals.Architectures: Architectures, ismatching, CPU, GPU, architecture, array_type, compatible_array_types, nonparametric_type

const JLGPU = GPU{JLBackend}

# make JLArrays compatible with standard GPU Architecture
Architectures.ismatching(arch::GPU, array_type::Type{<:JLArray}) = true
Architectures.ismatching(arch::Type{<:GPU}, array_type::Type{<:JLArray}) = true

Architectures.architecture(::JLArray) = GPU(JLArrays.JLBackend())
Architectures.architecture(::Type{<:JLArray}) = GPU(JLArrays.JLBackend())

# TODO: adjust once we drop KA 0.9 compat
# JLArrays ≤ 0.4 (KernelAbstractions 0.9) has its own device array type. JLArrays 0.5 (KernelAbstractions 0.10)
# runs kernels on KernelAbstractions' PoCL backend, whose device arrays are also those of the CPU: not mapped to JLGPU
@static if isdefined(JLArrays, :JLDeviceArray)
    Architectures.ismatching(arch::GPU, array_type::Type{<:JLArrays.JLDeviceArray}) = true
    Architectures.ismatching(arch::Type{<:GPU}, array_type::Type{<:JLArrays.JLDeviceArray}) = true
    Architectures.architecture(::Type{<:JLArrays.JLDeviceArray}) = GPU(JLArrays.JLBackend())
    Architectures.compatible_array_types(::JLGPU) = (JLArray, JLArrays.JLDeviceArray)
else
    Architectures.compatible_array_types(::JLGPU) = (JLArray,)
end

Architectures.on_architecture(::CPU, a::JLArray) = Array(a)
Architectures.on_architecture(::JLGPU, a::JLArray) = a
Architectures.on_architecture(::CPU, a::SubArray{<:Any, <:Any, <:JLArray}) = Array(a)

Architectures.on_architecture(::JLGPU, a::Array) = JLArray(a)
Architectures.on_architecture(::JLGPU, a::BitArray) = JLArray(a)
Architectures.on_architecture(::JLGPU, a::SubArray{<:Any, <:Any, <:Array}) = JLArray(a)
Architectures.on_architecture(::JLGPU, a::SubArray{<:Any, <:Any, <:JLArray}) = a
Architectures.on_architecture(::JLGPU, a::StepRangeLen) = a

Architectures.array_type(::Type{JLGPU}) = JLArray
Architectures.array_type(::JLGPU) = JLArray
Architectures.array_type(::JLGPU, NF::Type, N::Int) = JLArray{NF, N}
Architectures.nonparametric_type(::Type{<:JLArray}) = JLArray

end
