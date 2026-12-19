@inline _reserve!(v::Vector, n::Integer) = (length(v) < n && resize!(v, n); v)

"""
    sizehint!(buffer::PolygonBuffer, n)
    sizehint!(buffer::ParabolicPolygonBuffer, n)

Reserve storage for at least `n` vertices and return `buffer`. Buffers grow on
demand, so this is optional; it moves the allocation out of the first call that
would otherwise need it.
"""
Base.sizehint!(buffer::Union{PolygonBuffer, ParabolicPolygonBuffer}, n::Integer) =
    _ensure_capacity!(buffer, n)

"""
    sizehint!(workspace::Workspace; vertices, stencil_cells=9, nref=8)

Reserve storage in `workspace` for cells with at most `vertices` vertices,
reconstruction stencils of at most `stencil_cells` cells and level-set areas
with refinement `nref`, and return `workspace`. A workspace grows on demand, so
this is optional; after it, calls within these bounds do not allocate even the
first time.
"""
function Base.sizehint!(workspace::Workspace; vertices::Integer,
    stencil_cells::Integer=9, nref::Integer=8)
    vertices ≥ 3 || throw(ArgumentError("a cell has at least three vertices"))
    refined = nref * vertices
    approx = 2refined + 2
    _ensure_capacity!(workspace.clip, 3vertices)
    _ensure_capacity!(workspace.scratch, 3vertices)
    _ensure_capacity!(workspace.parabolic, 3vertices)
    _ensure_capacity!(workspace.refined, refined)
    _ensure_capacity!(workspace.approx, approx)
    _reserve!(workspace.offsets, 3vertices)
    _reserve!(workspace.stencil_vertices, stencil_cells * vertices)
    _reserve!(workspace.stencil_offsets, stencil_cells + 1)
    _reserve!(workspace.stencil_areas, stencil_cells)
    _reserve!(workspace.inside, refined)
    _reserve!(workspace.hf_edge, approx)
    return workspace
end
