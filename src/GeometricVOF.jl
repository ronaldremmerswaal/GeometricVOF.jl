"""
    GeometricVOF

Two-dimensional geometric volume-of-fluid primitives on Meshes.jl polygons with
Unitful coordinates. Cells are convex and counter-clockwise, and clipping stores
results in reusable `PolygonBuffer`s so warmed calls do not allocate.
"""
module GeometricVOF

using FastGaussQuadrature: gausslegendre
using LinearAlgebra
using Meshes
import Meshes: normal, nvertices
using PrecompileTools: @compile_workload
using Unitful
using StaticArrays

export PlanarHS, Parabola, PolygonBuffer, ParabolicPolygonBuffer, Workspace,
    nvertices, normal, complement, distance, smeasure, moments, second_moments,
    symmetric_difference, shift, lvira, mof, pmof, plvira, prost,
    donating_region, donating_region!

include("halfspace.jl")
include("initialization.jl")
include("parabola.jl")
include("sizehint.jl")
include("reconstruction.jl")
include("donating_region.jl")
include("utils.jl")
include("optimization.jl")
include("precompile.jl")

end
