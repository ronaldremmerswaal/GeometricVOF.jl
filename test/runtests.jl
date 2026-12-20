using GeometricVOF
using Meshes
using Optim
using Random
using StaticArrays
using Test
using Unitful

@testset verbose=true "GeometricVOF.jl" begin
    include("initialization.jl")
    include("halfspace.jl")
    include("symmetric_difference.jl")
    include("second_moments.jl")
    include("api.jl")
    include("parabola.jl")
    include("lvira.jl")
    include("donating_region.jl")
    include("allocations.jl")
    include("docs.jl")
    include("readme.jl")
    include("aqua.jl")
end
