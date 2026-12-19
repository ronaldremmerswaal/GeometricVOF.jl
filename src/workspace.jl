"""
    Workspace(point_type)
    Workspace(cell)

Reusable scratch storage for clipping, shifting, stencil gathering in the
reconstructions, and level-set initialization; `cell` sets only the point type.
Every internal vector grows on demand, so a workspace never throws for being
too small, and a warmed workspace performs no heap allocations in the public
kernels (except `prost`, which delegates to Optim.jl). A `Workspace` owns
mutable buffers and must not be shared between concurrent tasks; use one
workspace per task or chunk.

# Examples
```julia
using GeometricVOF, Meshes, StaticArrays, Unitful
cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
ws = Workspace(cell)
hs = PlanarHS(SVector(1.0, 0.0), 0.4u"m")
area = smeasure(hs, cell; workspace=ws)
```
"""
struct Workspace{P<:Point, T<:AbstractFloat, PB, A}
    clip::PolygonBuffer{P}
    scratch::PolygonBuffer{P}
    offsets::Vector{T}
    parabolic::PB
    stencil_vertices::Vector{P}
    stencil_offsets::Vector{Int}
    stencil_areas::Vector{A}
    refined::PolygonBuffer{P}
    approx::PolygonBuffer{P}
    inside::Vector{Bool}
    hf_edge::Vector{Bool}
end

function Workspace(::Type{P}) where {P<:Point}
    T = typeof(ustrip(zero(_coord_type(P))))
    A = typeof(_zero_area(P))
    PB = typeof(ParabolicPolygonBuffer(P))
    return Workspace{P, T, PB, A}(
        PolygonBuffer(P),
        PolygonBuffer(P),
        Vector{T}(undef, 0),
        ParabolicPolygonBuffer(P),
        Vector{P}(undef, 0),
        Int[1],
        Vector{A}(undef, 0),
        PolygonBuffer(P),
        PolygonBuffer(P),
        Bool[],
        Bool[],
    )
end

Workspace(cell) = Workspace(_point_type(cell))
