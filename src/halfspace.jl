"""
    PolygonBuffer(point_type; capacity=16)
    PolygonBuffer(cell; capacity=max(8, 3 * number of cell vertices))

Growable mutable polygon used by allocation-free `intersect!`, `shift`, and
reconstruction workspace paths. `capacity` sets the initial vertex storage;
storage grows on demand and a warmed buffer does not allocate. A buffer must
not be shared between concurrent tasks.
"""
mutable struct PolygonBuffer{P<:Point}
    const vertices::Vector{P}
    nr_verts::Int
    interface_index::Int
end

@inline _coord_type(::Type{P}) where {P<:Point} = Meshes.lentype(P)
@inline _coord_eps(::Type{P}) where {P<:Point} =
    eps(float(typeof(ustrip(zero(_coord_type(P))))))
@inline _coord_tol(::Type{P}) where {P<:Point} = √(_coord_eps(P))
@inline _zero_area(::Type{P}) where {P<:Point} =
    zero(zero(_coord_type(P)) * zero(_coord_type(P)))

PolygonBuffer(::Type{P}; capacity::Integer=16) where {P<:Point} =
    PolygonBuffer{P}(Vector{P}(undef, capacity), 0, 0)

"""
A polygonal cell accepted by the public API: a Meshes `Ngon`, a
`PolygonBuffer`, an `AbstractVector` of points, or an `NTuple` of points.
"""
const Cell = Union{Ngon, PolygonBuffer, AbstractVector{<:Point}, NTuple{N,<:Point} where N}

@inline _vertices(c::Ngon) = c.vertices
@inline _vertices(c::PolygonBuffer) = view(c.vertices, 1:c.nr_verts)
@inline _vertices(c::AbstractVector{<:Point}) = c
@inline _vertices(c::NTuple{N,<:Point}) where {N} = c

@inline _point_type(c::Cell) = eltype(_vertices(c))

PolygonBuffer(c::Cell; capacity::Integer=max(8, 3 * length(_vertices(c)))) =
    PolygonBuffer(_point_type(c); capacity=capacity)

@inline function _cell_centroid(c::Cell)
    verts = _vertices(c)
    n = length(verts)
    p1 = first(verts)
    sx = zero(p1.coords.x)
    sy = zero(p1.coords.y)
    @inbounds for vertex in verts
        sx += vertex.coords.x
        sy += vertex.coords.y
    end
    return Point(sx / n, sy / n)
end

"""Number of vertices currently stored in `buffer`."""
nvertices(buffer::PolygonBuffer) = buffer.nr_verts

"""Return whether `buffer` contains no vertices."""
Base.isempty(buffer::PolygonBuffer) = buffer.nr_verts == 0

"""Reset `buffer` to empty, clearing its interface index."""
Base.empty!(buffer::PolygonBuffer) =
    (buffer.nr_verts = 0; buffer.interface_index = 0; buffer)

"""Return a view of the filled vertex storage of `buffer`."""
Meshes.vertices(buffer::PolygonBuffer) = view(buffer.vertices, 1:buffer.nr_verts)

@inline function _ensure_capacity!(buffer::PolygonBuffer, required::Integer)
    length(buffer.vertices) < required &&
        resize!(buffer.vertices, max(required, max(2, 2 * length(buffer.vertices))))
    return buffer
end

include("workspace.jl")

abstract type HalfSpace{D} end

import Meshes: Ngon

"""
    PlanarHS(normal, shift)
    PlanarHS(angle, area, cell; workspace)

A two-dimensional half-space satisfying `normal ⋅ x ≤ shift`. Normals are
stored as immutable `SVector`s, including when constructed from ordinary
vectors. The three-argument form computes the shift that encloses `area` of
`cell`; `normal` is generated from `angle` and is therefore unit length.
"""
struct PlanarHS{D, T<:Real, Q<:Quantity} <: HalfSpace{D}
    𝛈::SVector{D, T}
    shift::Q
end

function PlanarHS(𝛈::AbstractVector{T}, shift::Q) where {T<:Real, Q<:Quantity}
    D = length(𝛈)
    return PlanarHS{D, T, Q}(SVector{D, T}(𝛈), shift)
end

function PlanarHS{D}(𝛈::AbstractVector{T}, shift::Q) where {D, T<:Real, Q<:Quantity}
    return PlanarHS{D, T, Q}(SVector{D, T}(𝛈), shift)
end

"""Return the outward normal of a planar half-space."""
normal(p::PlanarHS) = p.𝛈

complement(p::PlanarHS) = PlanarHS(-p.𝛈, -p.shift)

@inline distance(p::PlanarHS{2}, x::Point) =
    p.𝛈[1] * x.coords.x + p.𝛈[2] * x.coords.y - p.shift

function PlanarHS(θ::T, αvol::Quantity, c::Cell;
    workspace::Workspace=Workspace(c),
) where {T<:Real}
    𝛈 = angle_to_normal(θ)
    return PlanarHS{2}(𝛈, shift(c, 𝛈, αvol; workspace=workspace))
end

function PlanarHS(v1::Point, v2::Point)
    𝛈 = angle_to_normal(atan(v1.coords.x - v2.coords.x, v2.coords.y - v1.coords.y))
    return PlanarHS{2}(𝛈, 𝛈 ⋅ to(v1))
end

import Base: intersect

"""
    intersect(cell, halfspace)

Return the part of a 2D cell inside `halfspace`, or `nothing` when it is
empty. Use `intersect!` with a `PolygonBuffer` when this is a hot path.
"""
Base.intersect(c::Cell, p::PlanarHS{2}) =
    Ngon(Base.intersect!(PolygonBuffer(c), c, p))

Ngon(poly::PolygonBuffer) =
    poly.nr_verts < 3 ? nothing : Ngon(poly.vertices[1:poly.nr_verts]...)

@inline function _push_vertex!(out::PolygonBuffer, vertex::Point)
    if out.nr_verts == length(out.vertices)
        resize!(out.vertices, max(2, 2 * length(out.vertices)))
    end
    out.nr_verts += 1
    @inbounds out.vertices[out.nr_verts] = vertex
    return out.nr_verts
end

@inline function _intersect_vertices!(out::PolygonBuffer{P}, verts, p::PlanarHS{2};
    tol::Real=_coord_tol(P),
) where {P<:Point}
    nr_old_verts = length(verts)
    nr_old_verts == 0 && return (out.nr_verts = 0; out.interface_index = 0; out)

    out.nr_verts = 0
    out.interface_index = 0
    any_bisected = false
    entry_index = 0
    exit_index = 0
    pending_entry = false

    next_dist = zero(distance(p, verts[1]))
    next_inside = false
    @inbounds for index in 1:nr_old_verts
        curr_vert = verts[index]
        next_index = mod1(index + 1, nr_old_verts)
        if index == 1
            curr_dist = distance(p, curr_vert)
            curr_inside = curr_dist ≤ zero(curr_dist)
        else
            curr_dist = next_dist
            curr_inside = next_inside
        end
        next_vert = verts[next_index]
        next_dist = distance(p, next_vert)
        next_inside = next_dist ≤ zero(next_dist)

        if curr_inside
            idx = _push_vertex!(out, curr_vert)
            if pending_entry
                entry_index = idx
                pending_entry = false
            end
        end

        if curr_inside != next_inside
            any_bisected = true
            coeff = abs(curr_dist / (next_dist - curr_dist))
            if curr_inside
                if coeff > tol
                    exit_index = _push_vertex!(out,
                        curr_vert + coeff * (next_vert - curr_vert))
                else
                    # The exit point coincides with `curr_vert`, just written.
                    exit_index = out.nr_verts
                end
            else
                if coeff < 1 - tol
                    entry_index = _push_vertex!(out,
                        curr_vert + coeff * (next_vert - curr_vert))
                elseif next_index == 1
                    # The entry point coincides with the first vertex, which
                    # is the first written output vertex.
                    entry_index = 1
                else
                    pending_entry = true
                end
            end
        end
    end

    if any_bisected && out.nr_verts > 0
        idx = exit_index != 0 ? exit_index : entry_index
        out.interface_index = mod1(idx, out.nr_verts)
    end
    return out
end

function Base.intersect!(out::PolygonBuffer{P}, c::Cell, p::PlanarHS{2};
    tol::Real=_coord_tol(_point_type(c)),
) where {P<:Point}
    return _intersect_vertices!(out, _vertices(c), p; tol=tol)
end

"""Copy `from` into `to`, growing `to` as needed."""
function Base.copy!(to::PolygonBuffer{P}, from::PolygonBuffer) where {P<:Point}
    to === from && return to
    _ensure_capacity!(to, from.nr_verts)
    to.nr_verts = from.nr_verts
    to.interface_index = from.interface_index
    for i in 1:from.nr_verts
        @inbounds to.vertices[i] = from.vertices[i]
    end
    return to
end

"""Copy the vertices of a cell into `to`, growing it as needed."""
function Base.copy!(to::PolygonBuffer{P},
    from::Union{Ngon, AbstractVector{<:Point}, NTuple{N,<:Point} where N},
) where {P<:Point}
    verts = _vertices(from)
    n = length(verts)
    _ensure_capacity!(to, n)
    to.nr_verts = n
    to.interface_index = 0
    for i in 1:n
        @inbounds to.vertices[i] = verts[i]
    end
    return to
end

"""
    intersect!(out, subject, clipper; tol, scratch)

Clip `subject` against the boundary edges of `clipper` and store the result in
`out`. `clipper` must be a convex polygon given in counter-clockwise order;
zero-length clip edges are ignored. Reusing `scratch` avoids allocations.
"""
function Base.intersect!(out::PolygonBuffer, subject::Cell, clipper::Cell;
    tol::Real=_coord_tol(_point_type(subject)),
    scratch::PolygonBuffer=PolygonBuffer(subject),
)
    copy!(scratch, subject)
    clipper_vertices = _vertices(clipper)
    n = length(clipper_vertices)
    for index in 1:n
        curr_vert = clipper_vertices[index]
        next_vert = clipper_vertices[mod1(index + 1, n)]
        curr_vert == next_vert && continue
        intersect!(out, scratch, PlanarHS(curr_vert, next_vert); tol=tol)
        index < n && copy!(scratch, out)
    end
    return out
end

@inline function _smeasure_vertices(verts, nverts, zero_area)
    nverts < 3 && return zero_area
    @inbounds begin
        x0 = verts[1].coords.x
        y0 = verts[1].coords.y
        area = zero(x0 * y0)
        previous = verts[nverts]
        px = previous.coords.x - x0
        py = previous.coords.y - y0
        for index in 1:nverts
            current = verts[index]
            cx = current.coords.x - x0
            cy = current.coords.y - y0
            area += px * cy - py * cx
            px, py = cx, cy
        end
        return area / 2
    end
end

"""
    smeasure(cell_or_buffer)

Signed area of a polygon cell or buffer.
"""
function smeasure(c::Cell)
    verts = _vertices(c)
    return _smeasure_vertices(verts, length(verts), _zero_area(_point_type(c)))
end

"""
    smeasure(halfspace, cell; workspace)

Area of the portion of `cell` inside `halfspace`. Supply a reusable
`Workspace` to avoid allocations in a loop.
"""
@inline function _smeasure_planar(p::PlanarHS{2}, c::Cell, workspace::Workspace)
    out = workspace.clip
    intersect!(out, c, p)
    return out.nr_verts < 3 ? _zero_area(_point_type(c)) : smeasure(out)
end

function smeasure(p::PlanarHS{2}, c::Cell; workspace::Workspace=Workspace(c))
    return _smeasure_planar(p, c, workspace)
end

function smeasure(p::PlanarHS{2}, c::Ngon; workspace::Workspace=Workspace(c))
    return _smeasure_planar(p, c, workspace)
end

"""
    shift(cell, normal, area; workspace)

Find the half-space shift whose clipped signed area is `area`. `area` must lie
between zero and the polygon's signed area. The default is safe for cells
of any size; pass a reusable `Workspace` in repeated calls.
"""
function shift(c::Cell, 𝛈::AbstractVector, αvol::Quantity;
    workspace::Workspace=Workspace(c),
)
    return _shift(c, SVector{2}(𝛈), αvol, workspace)
end

function _shift(c::Cell, 𝛈::SVector{2}, αvol::Quantity, workspace::Workspace)
    verts = _vertices(c)
    nverts = length(verts)
    nverts > 0 || throw(ArgumentError("cannot find a shift for an empty polygon"))
    offsets = workspace.offsets
    length(offsets) < nverts && resize!(offsets, nverts)

    c_measure = smeasure(c)
    zero_area = zero(c_measure)
    area_eps = 8 * eps(float(typeof(ustrip(c_measure)))) * abs(c_measure)
    below = αvol < zero_area
    above = αvol > c_measure
    if below
        αvol ≥ zero_area - area_eps || throw(DomainError(αvol,
            "area must lie between zero and the polygon's signed area"))
    elseif above
        αvol ≤ c_measure + area_eps || throw(DomainError(αvol,
            "area must lie between zero and the polygon's signed area"))
    end

    @inbounds first_vertex = verts[1]
    shift_unit = oneunit(𝛈[1] * first_vertex.coords.x + 𝛈[2] * first_vertex.coords.y)
    @inbounds for index in 1:nverts
        vertex = verts[index]
        offsets[index] = ustrip((𝛈[1] * vertex.coords.x + 𝛈[2] * vertex.coords.y) / shift_unit)
    end
    sort!(view(offsets, 1:nverts))

    (below || αvol == zero_area) && return offsets[1] * shift_unit
    (above || αvol == c_measure) && return offsets[nverts] * shift_unit

    clip = workspace.clip
    αerr(shift_value) = smeasure(intersect!(clip, c,
        PlanarHS{2}(𝛈, shift_value * shift_unit))) - αvol

    αerr_previous = -αvol
    for index in 2:nverts
        αerr_current = index == nverts ? c_measure - αvol : αerr(offsets[index])
        αerr_current == zero_area && return offsets[index] * shift_unit

        if sign(αerr_current) != sign(αerr_previous)
            shift0 = offsets[index - 1]
            shift2 = offsets[index]
            shift1 = (shift0 + shift2) / 2
            h = shift2 - shift1
            h == 0 && continue

            αerr0 = ustrip(αerr_previous / (shift_unit * shift_unit))
            αerr1 = ustrip(αerr(shift1) / (shift_unit * shift_unit))
            αerr2 = ustrip(αerr_current / (shift_unit * shift_unit))
            A = (0.5αerr2 - αerr1 + 0.5αerr0) / h^2
            B = (αerr2 - αerr0) / (2h)
            C = αerr1
            x1, x2, _ = parabola_roots(A, B, C)
            root = shift0 ≤ x1 + shift1 ≤ shift2 ? x1 : x2
            return (shift1 + root) * shift_unit
        end
        αerr_previous = αerr_current
    end

    error("GeometricVOF.shift: no bracket found — possible numerical degeneracy (area=$αvol)")
end

function shift_extrema(c::Cell, 𝛈::AbstractVector)
    verts = _vertices(c)
    first_shift = 𝛈[1] * first(verts).coords.x + 𝛈[2] * first(verts).coords.y
    shift_min = first_shift
    shift_max = first_shift
    for vertex in verts
        value = 𝛈[1] * vertex.coords.x + 𝛈[2] * vertex.coords.y
        value < shift_min && (shift_min = value)
        value > shift_max && (shift_max = value)
    end
    return shift_min, shift_max
end

"""
    sorted_unique_approx(polygon; tol)

Remove adjacent approximately-equal vertices, returning `nothing` if fewer
than three remain.
"""
function sorted_unique_approx(c::Ngon; tol::Real=_coord_tol(eltype(c.vertices)))
    vs = vertices(c)
    remove = Int[]
    for (index, v1) in enumerate(vs)
        v2 = vs[index == length(vs) ? 1 : index + 1]
        if ustrip(abs(v1.coords.x - v2.coords.x)) < tol &&
           ustrip(abs(v1.coords.y - v2.coords.y)) < tol
            push!(remove, index)
        end
    end
    isempty(remove) && return c
    length(vs) - length(remove) < 3 && return nothing
    return Ngon(vs[setdiff(eachindex(vs), remove)]...)
end
