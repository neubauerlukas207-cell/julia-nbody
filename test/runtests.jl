using NBody
using Test
using LinearAlgebra: norm
using Random: Xoshiro
using StaticArrays: SVector

@testset "NBody" begin
    include("test_system.jl")
    include("test_integrators.jl")
    include("test_barneshut.jl")
    include("test_initial.jl")
    include("test_aqua.jl")
end
