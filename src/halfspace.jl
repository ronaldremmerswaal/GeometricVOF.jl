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

"""
    nvertices(buffer::PolygonBuffer)
    nvertices(buffer::ParabolicPolygonBuffer)

Return the number of vertices currently stored in `buffer`.
"""
nvertices(buffer::PolygonBuffer) = buffer.nr_verts

"""
    Base.isempty(buffer::PolygonBuffer)

Return whether `buffer` contains no vertices.
"""
Base.isempty(buffer::PolygonBuffer) = buffer.nr_verts == 0

"""
    Base.empty!(buffer::PolygonBuffer)

Reset `buffer` to zero vertices, clearing its interface index, and return it.
"""
Base.empty!(buffer::PolygonBuffer) =
    (buffer.nr_verts = 0; buffer.interface_index = 0; buffer)

"""
    Meshes.vertices(buffer::PolygonBuffer)

Return a view of the filled vertex storage of `buffer`. The view aliases the
buffer: it goes stale when the buffer is written to again.
"""
Meshes.vertices(buffer::PolygonBuffer) = view(buffer.vertices, 1:buffer.nr_verts)

@inline function _edge_tangent(v1::Point, v2::Point)
    dx = ustrip(v2.coords.x - v1.coords.x)
    dy = ustrip(v2.coords.y - v1.coords.y)
    invlen = inv(hypot(dx, dy))
    return SVector{2}(dx * invlen, dy * invlen)
end

@inline function _edge_normal(v1::Point, v2::Point)
    𝛕 = _edge_tangent(v1, v2)
    return SVector{2}(𝛕[2], -𝛕[1])
end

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

A two-dimensional half-space whose liquid side is `normal ⋅ x ≤ shift`; `shift`
carries length units and `area` has area units. Normals are stored as immutable
`SVector`s, including when constructed from ordinary vectors. In the
three-argument form `normal = (cos(angle), sin(angle))` is unit length and
`shift` encloses `area` of the convex, counter-clockwise `cell`;
`workspace::Workspace` is optional reusable scratch storage.

# Examples
```julia
using GeometricVOF, Meshes, StaticArrays, Unitful
cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
hs = PlanarHS(SVector(1.0, 0.0), 0.4u"m")   # x ≤ 0.4 m
area = smeasure(hs, cell)                    # 0.4 m²
hs_area = PlanarHS(0.0, 0.25u"m^2", cell)   # shift so the area is 0.25 m²
```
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

"""
    normal(region)

Return the outward unit normal of a region: the stored normal of a `PlanarHS`
(unit length when built from an angle) or of a `Parabola`.
"""
normal(p::PlanarHS) = p.𝛈

"""
    complement(region)

Return the complementary region on the other side of the interface; for a
`PlanarHS` this is `PlanarHS(-normal, -shift)` and for a `Parabola` the sign of
the curvature is flipped as well.
"""
complement(p::PlanarHS) = PlanarHS(-p.𝛈, -p.shift)

"""
    distance(region, point)

Signed level-set value of `region` at `point`: negative inside the liquid side
and positive outside. For a `PlanarHS` it is `normal ⋅ point - shift` in length
units; for a `Parabola` it adds the curvature term.
"""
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
    intersect(cell, halfspace::PlanarHS)

Return the part of a convex, counter-clockwise `cell` inside `halfspace` as a
Meshes `Ngon`, or `nothing` when the intersection has fewer than three
vertices. Use `intersect!` with a `PolygonBuffer` in hot loops.
"""
Base.intersect(c::Cell, p::PlanarHS{2}) =
    _to_ngon(Base.intersect!(PolygonBuffer(c), c, p))

@inline function _to_ngon(poly::PolygonBuffer)
    poly.nr_verts < 3 && return nothing
    return Ngon(poly.vertices[1:poly.nr_verts]...)
end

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

"""
    intersect!(out::PolygonBuffer, subject, halfspace::PlanarHS; tol)

Clip the convex, counter-clockwise `subject` (an `Ngon`, `PolygonBuffer`, point
vector or point tuple) to `normal ⋅ x ≤ shift`, store the result in `out`, and
return `out`. `tol` is the dimensionless vertex-coincidence tolerance along a
cut edge; the intersection index records the cut edge for reconstructions.
`out` must not alias `subject`.
"""
function Base.intersect!(out::PolygonBuffer{P}, c::Cell, p::PlanarHS{2};
    tol::Real=_coord_tol(_point_type(c)),
) where {P<:Point}
    return _intersect_vertices!(out, _vertices(c), p; tol=tol)
end

"""
    Base.copy!(to::PolygonBuffer, from::PolygonBuffer)

Copy the vertices and interface index of `from` into `to`, growing `to` as
needed, and return `to`.
"""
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

"""
    Base.copy!(to::PolygonBuffer, from)

Copy the vertices of the polygon cell `from` into `to`, growing `to` as needed
and clearing its interface index, and return `to`.
"""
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
    intersect!(out::PolygonBuffer, subject, clipper; tol, scratch)

Clip `subject` against the boundary edges of the convex, counter-clockwise
`clipper`, store the result in `out`, and return `out`. `tol` is the
dimensionless cut-edge tolerance and `scratch::PolygonBuffer` is reusable
intermediate storage (no allocation when warmed); zero-length clip edges are
ignored. `out` and `scratch` must be distinct buffers, and neither may be the
`clipper`.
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
    smeasure(region, cell; workspace)
    smeasure(Φ, cell; nref=8, maxdepth=4, workspace)

Signed area of a polygon cell or buffer (positive for counter-clockwise
vertices), or the area of the part of the convex, counter-clockwise `cell`
where `region` is liquid; `region` is a `PlanarHS` or `Parabola`. In the
level-set form `Φ(x, y) ≤ 0` is inside for real-valued `Φ` and `Φ(x, y) == true`
is inside for a Boolean predicate, with `nref` edge subdivisions, recursive
`maxdepth` triangle subdivision, and optional reusable `workspace::Workspace`.
Areas carry the squared coordinate units.

# Examples
```julia
using GeometricVOF, Meshes, StaticArrays, Unitful
cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
hs = PlanarHS(SVector(1.0, 0.0), 0.4u"m")
smeasure(cell)        # 1.0 m²
smeasure(hs, cell)    # 0.4 m²
```
"""
function smeasure(c::Cell)
    verts = _vertices(c)
    return _smeasure_vertices(verts, length(verts), _zero_area(_point_type(c)))
end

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

Find the half-space shift `s` (in length units) such that the convex,
counter-clockwise `cell` clipped to `normal ⋅ x ≤ s` has signed area `area`
(area units), with `0 ≤ area ≤ smeasure(cell)` up to round-off. `workspace`
is reusable scratch storage and makes repeated calls allocation-free; a
`DomainError` is thrown when `area` lies outside the cell's area range.

# Examples
```julia
using GeometricVOF, Meshes, StaticArrays, Unitful
cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
n = SVector(1.0, 0.0)
s = shift(cell, n, 0.25u"m^2")   # 0.25 m
hs = PlanarHS(n, s)
```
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
            x1, x2, imag = parabola_roots(A, B, C)
            if imag == zero(imag)
                candidate = shift1 + x1
                if shift0 ≤ candidate ≤ shift2
                    return candidate * shift_unit
                end
                candidate = shift1 + x2
                if shift0 ≤ candidate ≤ shift2
                    return candidate * shift_unit
                end
            end
            lo = shift0 - shift1
            hi = shift2 - shift1
            bracket_scale = max(abs(shift0), abs(shift2), h)
            root_tol = 64 * eps(one(h)) * bracket_scale
            root = zero(h)
            found = false
            if imag == zero(imag)
                if isfinite(x1) && lo - root_tol ≤ x1 ≤ hi + root_tol
                    root = clamp(x1, lo, hi)
                    found = true
                elseif isfinite(x2) && lo - root_tol ≤ x2 ≤ hi + root_tol
                    root = clamp(x2, lo, hi)
                    found = true
                end
            end
            if !found
                # The quadratic is degenerate or its roots miss the bracket
                # by roundoff; use the linear endpoint interpolation or
                # safeguard with bisection when that denominator vanishes.
                denominator = αerr2 - αerr0
                linear_root = denominator == zero(denominator) ?
                    oftype(h, NaN) : -h * (αerr2 + αerr0) / denominator
                if isfinite(linear_root)
                    root = clamp(linear_root, lo, hi)
                else
                    left_shift = shift0
                    right_shift = shift2
                    left_err = αerr_previous
                    for _ in 1:60
                        middle = (left_shift + right_shift) / 2
                        middle_err = αerr(middle)
                        if middle_err == zero_area
                            return middle * shift_unit
                        elseif sign(middle_err) == sign(left_err)
                            left_shift = middle
                            left_err = middle_err
                        else
                            right_shift = middle
                        end
                    end
                    root = (left_shift + right_shift) / 2 - shift1
                end
            end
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

