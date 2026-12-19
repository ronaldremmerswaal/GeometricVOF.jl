module GeometricVOF

using FastGaussQuadrature: gausslegendre
using LinearAlgebra
using Meshes
import Meshes: normal, nvertices
using Roots
using Optim
using Unitful
using StaticArrays

export PlanarHS, Parabola, PolygonBuffer, ParabolicPolygonBuffer, Workspace, nvertices
export measure, intersect, intersect!, complement, shift, lvira, distance, donating_region,
    smeasure, moments, symmetric_difference, normal, normal!, tangent, tangent!, sorted_unique_approx, donating_region!,
    mof, pmof, plvira, prost

include("halfspace.jl")
include("initialization.jl")
include("parabola.jl")
include("reconstruction.jl")
include("donating_region.jl")
include("utils.jl")
include("optimization.jl")

end
