"""
    Parabola(normal, shift, curvature, origin)

An oriented parabolic interface in two dimensions. Its liquid side is
`normal ⋅ (x - origin) - shift + curvature / 2 * (tangent ⋅ (x - origin))^2 ≤ 0`
with `tangent = (-normal[2], normal[1])`. `normal` is unit length, `shift` and
`origin` carry length units, and `curvature` has inverse-length units. `origin`
is the point about which the local parabolic coordinates are measured.

# Examples
```julia
using GeometricVOF, Meshes, StaticArrays, Unitful
cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
origin = Point(0u"m", 0u"m")
curve = Parabola(SVector(0.0, 1.0), 0.4u"m", -0.2u"m^-1", origin)
area = smeasure(curve, cell)
```
"""
struct Parabola{T<:Real,S<:Quantity,K<:Quantity,P<:Point}
    𝛈::SVector{2,T}
    shift::S
    curvature::K
    origin::P
end

function Parabola(𝛈::AbstractVector{T}, shift::S, curvature::K, origin::P) where
    {T<:Real,S<:Quantity,K<:Quantity,P<:Point}
    length(𝛈) == 2 || throw(DimensionMismatch("a 2D parabola needs a two-component normal"))
    return Parabola{T,S,K,P}(SVector{2,T}(𝛈), shift, curvature, origin)
end

Base.convert(::Type{C}, p::C) where {C<:Parabola} = p
function Base.convert(::Type{Parabola{T,S,K,P}}, p::Parabola) where
    {T<:Real,S<:Quantity,K<:Quantity,P<:Point}
    return Parabola{T,S,K,P}(SVector{2,T}(p.𝛈), convert(S, p.shift),
        convert(K, p.curvature), convert(P, p.origin))
end

normal(p::Parabola) = p.𝛈
complement(p::Parabola) = Parabola(-p.𝛈, -p.shift, -p.curvature, p.origin)

@inline function distance(p::Parabola, x::Point)
    dx = x.coords.x - p.origin.coords.x
    dy = x.coords.y - p.origin.coords.y
    τ = -p.𝛈[2] * dx + p.𝛈[1] * dy
    return p.𝛈[1] * dx + p.𝛈[2] * dy - p.shift + p.curvature * τ^2 / 2
end

"""
    ParabolicPolygonBuffer(point_type; capacity=32)
    ParabolicPolygonBuffer(cell; capacity=max(8, 3 * number of cell vertices))

Growable polygonal representation of a clipped parabolic region. `capacity`
sets the initial storage for vertices and arc flags, which grow on demand so a
warmed buffer does not allocate. Each entry in `parabolic_faces` describes the
edge beginning at the corresponding vertex; `true` means that edge is the
parabolic arc rather than the straight chord joining its endpoints. A buffer
must not be shared between concurrent tasks.
"""
mutable struct ParabolicPolygonBuffer{P<:Point, C<:Parabola, M}
    const vertices::Vector{P}
    const parabolic_faces::Vector{Bool}
    nr_verts::Int
    curve::C
    complement::Bool
    original_moments::M
end

@inline function _parabolic_buffer_types(::Type{P}) where {P<:Point}
    Q = _coord_type(P)
    R = typeof(ustrip(zero(Q)))
    K = typeof(oneunit(Q) / oneunit(Q)^2)
    C = Parabola{R, Q, K, P}
    M = typeof(_zero_moments(P))
    return C, M
end

@inline function _zero_parabola(::Type{P}) where {P<:Point}
    Q = _coord_type(P)
    R = typeof(ustrip(zero(Q)))
    K = typeof(oneunit(Q) / oneunit(Q)^2)
    origin = convert(P, Point(zero(Q), zero(Q)))
    return Parabola(SVector{2, R}(zero(R), zero(R)), zero(Q), zero(K), origin)
end

function ParabolicPolygonBuffer(::Type{P}; capacity::Integer=32) where {P<:Point}
    C, M = _parabolic_buffer_types(P)
    return ParabolicPolygonBuffer{P, C, M}(
        Vector{P}(undef, capacity), Vector{Bool}(undef, capacity), 0,
        _zero_parabola(P), false, _zero_moments(P))
end

ParabolicPolygonBuffer(c::Cell; capacity::Integer=max(8, 3 * length(_vertices(c)))) =
    ParabolicPolygonBuffer(_point_type(c); capacity=capacity)

nvertices(buffer::ParabolicPolygonBuffer) = buffer.nr_verts

@inline function _ensure_capacity!(buffer::ParabolicPolygonBuffer, required::Integer)
    length(buffer.vertices) < required && begin
        newlen = max(required, max(2, 2 * length(buffer.vertices)))
        resize!(buffer.vertices, newlen)
        resize!(buffer.parabolic_faces, newlen)
    end
    return buffer
end

@inline function _push_vertex!(buffer::ParabolicPolygonBuffer, vertex::Point)
    if buffer.nr_verts == length(buffer.vertices)
        newlen = max(2, 2 * length(buffer.vertices))
        resize!(buffer.vertices, newlen)
        resize!(buffer.parabolic_faces, newlen)
    end
    buffer.nr_verts += 1
    @inbounds buffer.vertices[buffer.nr_verts] = vertex
    @inbounds buffer.parabolic_faces[buffer.nr_verts] = false
    return buffer.nr_verts
end

@inline function _polygon_moments(vertices, nverts::Integer, fallback)
    nverts < 3 && return zero(fallback[1]), zero(fallback[2])
    ref_x = vertices[1].coords.x
    ref_y = vertices[1].coords.y
    previous = vertices[nverts]
    px = previous.coords.x - ref_x
    py = previous.coords.y - ref_y
    area = zero(px * py)
    moment_x = zero(px * px * py)
    moment_y = zero(px * py * py)
    for index in 1:nverts
        current = vertices[index]
        cx = current.coords.x - ref_x
        cy = current.coords.y - ref_y
        cross = px * cy - py * cx
        area += cross
        moment_x += cross * (px + cx)
        moment_y += cross * (py + cy)
        px, py = cx, cy
    end
    raw_area = area / 2
    moment_x_rel = moment_x / 6
    moment_y_rel = moment_y / 6
    return raw_area,
        SVector(moment_x_rel + ref_x * raw_area, moment_y_rel + ref_y * raw_area)
end

@inline function _zero_moments(::Type{P}) where {P<:Point}
    x = zero(_coord_type(P))
    area = zero(x * x)
    moment = zero(x * x * x)
    return area, SVector(moment, moment)
end

@inline function _zero_second_moments_from(dx, dy)
    area = zero(dx * dy)
    first = SVector(zero(dx * dx * dy), zero(dx * dy * dy))
    xx = zero(dx * dx * dx * dx)
    yy = zero(dy * dy * dy * dy)
    xy = zero(dx * dx * dy * dy)
    second = SMatrix{2,2}(xx, xy, xy, yy)
    return area, first, second
end

@inline function _zero_second_moments(::Type{P}, origin::Point) where {P<:Point}
    dx = zero(_coord_type(P)) - origin.coords.x
    dy = zero(_coord_type(P)) - origin.coords.y
    return _zero_second_moments_from(dx, dy)
end

@inline function _zero_second_moments(origin::Point)
    return _zero_second_moments_from(
        zero(origin.coords.x), zero(origin.coords.y))
end

@inline function _second_moments_fallback(vertex::Point, origin::Point)
    dx = vertex.coords.x - origin.coords.x
    dy = vertex.coords.y - origin.coords.y
    return _zero_second_moments_from(dx, dy)
end

@inline function _polygon_second_moments(vertices, nverts::Integer,
    origin::Point, fallback)
    nverts < 3 && return fallback
    ox = origin.coords.x
    oy = origin.coords.y
    previous = @inbounds vertices[nverts]
    px = previous.coords.x - ox
    py = previous.coords.y - oy
    area = zero(px * py)
    moment_x = zero(px * px * py)
    moment_y = zero(px * py * py)
    moment_xx = zero(px * px * px * py)
    moment_yy = zero(px * py * py * py)
    moment_xy = zero(px * px * py * py)
    @inbounds for index in 1:nverts
        current = vertices[index]
        cx = current.coords.x - ox
        cy = current.coords.y - oy
        cross = px * cy - py * cx
        area += cross
        moment_x += cross * (px + cx)
        moment_y += cross * (py + cy)
        moment_xx += cross * (px * px + px * cx + cx * cx)
        moment_yy += cross * (py * py + py * cy + cy * cy)
        moment_xy += cross * (2 * px * py + px * cy + cx * py + 2 * cx * cy)
        px, py = cx, cy
    end
    raw_area = area / 2
    first = SVector(moment_x / 6, moment_y / 6)
    second = SMatrix{2,2}(moment_xx / 12, moment_xy / 24,
        moment_xy / 24, moment_yy / 12)
    return raw_area, first, second
end

@inline function _point_type(::ParabolicPolygonBuffer{P}) where {P<:Point}
    return P
end



@inline function _parabolic_face_geometry(p::Parabola, v1::Point, v2::Point)
    dx1 = v1.coords.x - p.origin.coords.x
    dy1 = v1.coords.y - p.origin.coords.y
    dx2 = v2.coords.x - p.origin.coords.x
    dy2 = v2.coords.y - p.origin.coords.y
    τ1 = -p.𝛈[2] * dx1 + p.𝛈[1] * dy1
    τ2 = -p.𝛈[2] * dx2 + p.𝛈[1] * dy2
    Δτ = τ2 - τ1
    η1 = p.𝛈[1] * dx1 + p.𝛈[2] * dy1 - p.shift
    η2 = p.𝛈[1] * dx2 + p.𝛈[2] * dy2 - p.shift
    d1 = η1 + p.curvature * τ1^2 / 2
    d2 = η2 + p.curvature * τ2^2 / 2
    Δarea = -Δτ * (d1 + d2) / 2 + p.curvature * Δτ^3 / 12
    return Δτ, τ1, τ2, η1, η2, Δarea
end

@inline function _parabolic_area_correction(p::Parabola, v1::Point, v2::Point)
    Δτ, _, _, η1, _, Δarea = _parabolic_face_geometry(p, v1, v2)
    Δτ == zero(Δτ) && return zero(η1 * Δτ)
    return Δarea
end

function _parabolic_correction(p::Parabola, v1::Point, v2::Point)
    dx1 = v1.coords.x - p.origin.coords.x
    dy1 = v1.coords.y - p.origin.coords.y
    dx2 = v2.coords.x - p.origin.coords.x
    dy2 = v2.coords.y - p.origin.coords.y
    Δτ, τ1, τ2, η1, η2, Δarea = _parabolic_face_geometry(p, v1, v2)
    Δτ == zero(Δτ) && return zero(dx1 * dy1), SVector(
        zero(dx1 * dx1 * dy1), zero(dx1 * dy1 * dy1))

    a = (η2 - η1) / Δτ
    b = (η1 + η2) / 2 - a * (τ1 + τ2) / 2
    i0 = Δτ
    i1 = Δτ * (τ1 + τ2) / 2
    i2 = Δτ * (τ1^2 + τ1 * τ2 + τ2^2) / 3
    i3 = Δτ * (τ1 + τ2) * (τ1^2 + τ2^2) / 4
    i4 = Δτ * (τ1^4 + τ1^3 * τ2 + τ1^2 * τ2^2 + τ1 * τ2^3 + τ2^4) / 5

    # Integral of (parabola - chord) in local (τ, η) coordinates.
    Δτmoment = -p.curvature * i3 / 2 - a * i2 - b * i1
    Δηmoment = p.curvature^2 * i4 / 8 -
        (a^2 * i2 + 2a * b * i1 + b^2 * i0) / 2
    Δnormal = p.shift * Δarea + Δηmoment
    Δx = p.origin.coords.x * Δarea + p.𝛈[1] * Δnormal - p.𝛈[2] * Δτmoment
    Δy = p.origin.coords.y * Δarea + p.𝛈[2] * Δnormal + p.𝛈[1] * Δτmoment
    return Δarea, SVector(Δx, Δy)
end

function moments(poly::ParabolicPolygonBuffer)
    raw_area, raw_moment = _polygon_moments(poly.vertices, poly.nr_verts, poly.original_moments)
    if poly.nr_verts ≥ 2
        @inbounds for index in 1:poly.nr_verts
            poly.parabolic_faces[index] || continue
            Δarea, Δmoment = _parabolic_correction(poly.curve, poly.vertices[index],
                poly.vertices[mod1(index + 1, poly.nr_verts)])
            raw_area += Δarea
            raw_moment += Δmoment
        end
    end
    return poly.complement ?
        (poly.original_moments[1] - raw_area, poly.original_moments[2] - raw_moment) :
        (raw_area, raw_moment)
end

function second_moments(poly::ParabolicPolygonBuffer, origin::Point)
    if poly.complement
        throw(ArgumentError("second_moments supports planar polygons only"))
    end
    @inbounds for index in 1:poly.nr_verts
        poly.parabolic_faces[index] &&
            throw(ArgumentError("second_moments supports planar polygons only"))
    end
    if poly.nr_verts == 0
        fallback = _zero_second_moments(_point_type(poly), origin)
    else
        fallback = _second_moments_fallback(@inbounds(poly.vertices[1]), origin)
    end
    return _polygon_second_moments(poly.vertices, poly.nr_verts, origin, fallback)
end

function _parabolic_buffer_raw_area(poly::ParabolicPolygonBuffer)
    nverts = poly.nr_verts
    if nverts < 3
        raw_area = zero(poly.original_moments[1])
    else
        verts = poly.vertices
        @inbounds begin
            ref_x = verts[1].coords.x
            ref_y = verts[1].coords.y
            previous = verts[nverts]
            px = previous.coords.x - ref_x
            py = previous.coords.y - ref_y
            area = zero(px * py)
            for index in 1:nverts
                current = verts[index]
                cx = current.coords.x - ref_x
                cy = current.coords.y - ref_y
                area += px * cy - py * cx
                px, py = cx, cy
            end
            raw_area = area / 2
        end
    end
    if nverts ≥ 2
        @inbounds for index in 1:nverts
            poly.parabolic_faces[index] || continue
            raw_area += _parabolic_area_correction(poly.curve, poly.vertices[index],
                poly.vertices[mod1(index + 1, nverts)])
        end
    end
    return raw_area
end

function _parabolic_buffer_area(poly::ParabolicPolygonBuffer)
    raw_area = _parabolic_buffer_raw_area(poly)
    return poly.complement ? poly.original_moments[1] - raw_area : raw_area
end

smeasure(poly::ParabolicPolygonBuffer) = _parabolic_buffer_area(poly)

@inline function _same_point(v1::Point, v2::Point; tol::Real=32eps())
    return abs(ustrip(v1.coords.x - v2.coords.x)) ≤ tol &&
           abs(ustrip(v1.coords.y - v2.coords.y)) ≤ tol
end

function _append_parabolic_vertex!(out::ParabolicPolygonBuffer, vertex::Point,
    previous_is_parabolic::Bool)
    if out.nr_verts > 0 && _same_point(out.vertices[1], vertex)
        out.parabolic_faces[out.nr_verts] = previous_is_parabolic
        return out
    elseif out.nr_verts > 0 && _same_point(out.vertices[out.nr_verts], vertex)
        return out
    end
    if out.nr_verts > 0
        out.parabolic_faces[out.nr_verts] = previous_is_parabolic
    end
    _push_vertex!(out, vertex)
    return out
end

function _edge_roots(p::Parabola, v1::Point, v2::Point)
    dx = v2.coords.x - v1.coords.x
    dy = v2.coords.y - v1.coords.y
    rx = v1.coords.x - p.origin.coords.x
    ry = v1.coords.y - p.origin.coords.y
    τ0 = -p.𝛈[2] * rx + p.𝛈[1] * ry
    τd = -p.𝛈[2] * dx + p.𝛈[1] * dy
    A = p.curvature * τd^2 / 2
    B = p.𝛈[1] * dx + p.𝛈[2] * dy + p.curvature * τ0 * τd
    C = p.𝛈[1] * rx + p.𝛈[2] * ry - p.shift + p.curvature * τ0^2 / 2
    root1 = 0.0
    root2 = 0.0
    nroots = 0
    if A == zero(A)
        if B != zero(B)
            root1 = ustrip(-C / B)
            nroots = 1
        end
    else
        # Normalize before solving: the stable q-form avoids cancellation for
        # an interface almost parallel to an input edge.
        b = ustrip(B / A)
        c = ustrip(C / A)
        discriminant = b^2 - 4c
        if discriminant ≥ 0
            q = -(b + copysign(sqrt(discriminant), b)) / 2
            if q == 0
                root1 = -b / 2
                root2 = root1
            else
                root1 = q
                root2 = c / q
            end
            nroots = 2
        end
    end
    valid1 = nroots ≥ 1 && 32eps() < root1 < 1 - 32eps()
    valid2 = nroots == 2 && 32eps() < root2 < 1 - 32eps()
    if valid1 && valid2
        root1 > root2 && ((root1, root2) = (root2, root1))
        return abs(root1 - root2) ≤ 64eps() ? (root1, 0.0, 1) : (root1, root2, 2)
    elseif valid1
        return root1, 0.0, 1
    elseif valid2
        return root2, 0.0, 1
    end
    return 0.0, 0.0, 0
end

@inline _edge_point(v1::Point, v2::Point, s::Real) = v1 + s * (v2 - v1)

@inline function _edge_subinterval_inside(p::Parabola, v1::Point, v2::Point, s::Real)
    d = distance(p, v1)
    return distance(p, _edge_point(v1, v2, s)) ≤ zero(d)
end

function _clip_negative_parabola!(out::ParabolicPolygonBuffer, verts, p::Parabola)
    nverts = length(verts)
    out.nr_verts = 0
    nverts == 0 && return out
    all_inside = true
    @inbounds for index in 1:nverts
        value = distance(p, verts[index])
        all_inside &= value ≤ zero(value)
    end
    if all_inside
        has_root = false
        @inbounds for index in 1:nverts
            v1 = verts[index]
            v2 = verts[mod1(index + 1, nverts)]
            _, _, nroots = _edge_roots(p, v1, v2)
            if nroots > 0
                has_root = true
                break
            end
        end
        if !has_root
            for vertex in verts
                _append_parabolic_vertex!(out, vertex, false)
            end
            out.nr_verts > 0 && (out.parabolic_faces[out.nr_verts] = false)
            return out
        end
    end

    # The state of a vertex is the state of the first sub-interval of its
    # outgoing edge, determined from that sub-interval's midpoint.  This keeps
    # vertices lying on (or within the root-exclusion window of) the curve
    # from being misclassified as outside.
    first_index = 1
    @inbounds for index in 1:nverts
        v1 = verts[index]
        v2 = verts[mod1(index + 1, nverts)]
        root1, _, nroots = _edge_roots(p, v1, v2)
        inside = _edge_subinterval_inside(p, v1, v2,
            (nroots > 0 ? root1 : 1.0) / 2)
        if inside
            first_index = index
            break
        end
    end

    previous_index = mod1(first_index - 1, nverts)
    @inbounds pv1, pv2 = verts[previous_index], verts[first_index]
    proot1, proot2, pnroots = _edge_roots(p, pv1, pv2)
    previous_s = pnroots == 0 ? 0.5 :
        (pnroots == 1 ? (proot1 + 1.0) / 2 : (proot2 + 1.0) / 2)
    previous_inside = _edge_subinterval_inside(p, pv1, pv2, previous_s)

    first_is_entry = false
    @inbounds for offset in 0:nverts-1
        index = mod1(first_index + offset, nverts)
        next_index = mod1(index + 1, nverts)
        v1, v2 = verts[index], verts[next_index]
        root1, root2, nroots = _edge_roots(p, v1, v2)
        inside = _edge_subinterval_inside(p, v1, v2,
            (nroots > 0 ? root1 : 1.0) / 2)
        if !previous_inside && inside
            if out.nr_verts == 0
                first_is_entry = true
            end
            _append_parabolic_vertex!(out, v1, true)
        end
        for root_index in 1:nroots
            root = root_index == 1 ? root1 : root2
            next_root = root_index == nroots ? 1.0 : root2
            right_inside = _edge_subinterval_inside(p, v1, v2,
                (root + next_root) / 2)
            if inside != right_inside
                if !inside && out.nr_verts == 0
                    first_is_entry = true
                end
                _append_parabolic_vertex!(out, _edge_point(v1, v2, root), !inside)
            end
            inside = right_inside
        end
        inside && _append_parabolic_vertex!(out, v2, false)
        previous_inside = inside
    end
    if out.nr_verts > 0 && first_is_entry
        out.parabolic_faces[out.nr_verts] = true
    end
    return out
end

"""
    intersect!(out::ParabolicPolygonBuffer, cell, parabola::Parabola)

Clip the convex, counter-clockwise `cell` to the liquid side of `parabola`,
store the result in `out`, and return `out`. The output retains which faces are
arcs, so `smeasure(out)` and `moments(out)` are exact up to floating-point
round-off; the implementation clips the complement for positive curvature,
where the retained side can otherwise be non-convex.
"""
function Base.intersect!(out::ParabolicPolygonBuffer, c::Cell, p::Parabola)
    p = convert(typeof(out.curve), p)
    out.original_moments = moments(c)
    out.curve = p
    out.complement = p.curvature > zero(p.curvature)
    pwork = out.complement ? complement(p) : p
    out.curve = pwork
    return _clip_negative_parabola!(out, _vertices(c), pwork)
end

"""
    intersect(cell, parabola::Parabola)

Return the part of a convex, counter-clockwise `cell` on the liquid side of
`parabola` as a `ParabolicPolygonBuffer`. Test for emptiness with
`smeasure(buffer)`, not with the vertex count: for positive curvature the
buffer stores the clipped complement. Use `intersect!` with a reusable buffer
in hot loops.
"""
function Base.intersect(c::Cell, p::Parabola)
    out = ParabolicPolygonBuffer(c)
    return intersect!(out, c, p)
end

@inline function _smeasure_parabola(p::Parabola, c::Cell, workspace::Workspace)
    out = workspace.parabolic
    intersect!(out, c, p)
    return smeasure(out)
end

function smeasure(p::Parabola, c::Cell; workspace::Workspace=Workspace(c))
    return _smeasure_parabola(p, c, workspace)
end

function smeasure(p::Parabola, c::Ngon; workspace::Workspace=Workspace(c))
    return _smeasure_parabola(p, c, workspace)
end

function moments(p::Union{PlanarHS{2},Parabola}, c::Cell;
    workspace::Workspace=Workspace(c))
    if p isa PlanarHS
        out = workspace.clip
        intersect!(out, c, p)
        return moments(out)
    end
    out = workspace.parabolic
    intersect!(out, c, p)
    return moments(out)
end

function _parabolic_buffer_shift_derivative(poly::ParabolicPolygonBuffer)
    p = poly.curve
    nverts = poly.nr_verts
    extent = zero(p.shift)
    nverts < 2 && return extent
    @inbounds for index in 1:nverts
        poly.parabolic_faces[index] || continue
        v1 = poly.vertices[index]
        v2 = poly.vertices[mod1(index + 1, nverts)]
        dx1 = v1.coords.x - p.origin.coords.x
        dy1 = v1.coords.y - p.origin.coords.y
        dx2 = v2.coords.x - p.origin.coords.x
        dy2 = v2.coords.y - p.origin.coords.y
        τ1 = -p.𝛈[2] * dx1 + p.𝛈[1] * dy1
        τ2 = -p.𝛈[2] * dx2 + p.𝛈[1] * dy2
        extent += τ2 - τ1
    end
    return extent
end

const _PARABOLIC_SHIFT_MAXITERS = 60

function _parabolic_shift(c::Cell, 𝛈::SVector{2}, curvature::Quantity,
    origin::Point, target_area::Quantity; workspace::Workspace=Workspace(c),
    guess=nothing)
    return _parabolic_shift(c, 𝛈, curvature, origin, target_area, guess,
        workspace)
end

function _parabolic_shift(c::Cell, 𝛈::SVector{2}, curvature::Quantity,
    origin::Point, target_area::Quantity, guess, workspace::Workspace)
    total_area = smeasure(c)
    lo = zero(total_area)
    tolerance = 8 * eps(ustrip(total_area)) * unit(total_area)
    if target_area < lo
        lo - target_area ≤ tolerance || throw(DomainError(target_area,
            "area must lie between zero and the polygon's signed area"))
        target_area = lo
    elseif target_area > total_area
        target_area - total_area ≤ tolerance || throw(DomainError(target_area,
            "area must lie between zero and the polygon's signed area"))
        target_area = total_area
    end
    verts = _vertices(c)
    τmax = zero(first(verts).coords.x - origin.coords.x)
    ηmin = 𝛈[1] * (first(verts).coords.x - origin.coords.x) +
           𝛈[2] * (first(verts).coords.y - origin.coords.y)
    ηmax = ηmin
    for vertex in verts
        dx, dy = vertex.coords.x - origin.coords.x, vertex.coords.y - origin.coords.y
        τ = -𝛈[2] * dx + 𝛈[1] * dy
        η = 𝛈[1] * dx + 𝛈[2] * dy
        abs(τ) > τmax && (τmax = abs(τ))
        η < ηmin && (ηmin = η)
        η > ηmax && (ηmax = η)
    end
    padding = abs(curvature) * τmax^2 / 2
    lower, upper = ηmin - padding, ηmax + padding
    target_area == zero(target_area) && return lower
    target_area == total_area && return upper

    fraction = ustrip(target_area / total_area)
    # Near-empty or near-full targets can lie in a flat or noise-limited area
    # band; bisection is robust there.
    force_bisection = fraction < 1e-6 || fraction > 1 - 1e-6

    width = upper - lower
    bracket_scale = max(abs(ustrip(lower)), abs(ustrip(upper)),
        ustrip(width))
    width_tolerance = 8 * eps(bracket_scale) * unit(width)
    shift_tolerance = 1e-13 * bracket_scale * unit(width)

    if force_bisection
        s = (lower + upper) / 2
    else
        s = lower + (target_area / total_area) * (upper - lower)
        if guess !== nothing
            g = convert(typeof(s), guess)
            lower < g < upper && (s = g)
        else
            # The planar shift solver promotes Float32 arithmetic, so those
            # cells start from bracket interpolation instead.
            T = typeof(ustrip(s))
            if T !== Float32 && T !== Float16
                offset = 𝛈[1] * origin.coords.x + 𝛈[2] * origin.coords.y
                planar = convert(typeof(s),
                    shift(c, 𝛈, target_area; workspace=workspace) - offset)
                lower < planar < upper && (s = planar)
            end
        end
    end

    out = workspace.parabolic
    for _ in 1:_PARABOLIC_SHIFT_MAXITERS
        p = Parabola(𝛈, s, curvature, origin)
        intersect!(out, c, p)
        raw_area = _parabolic_buffer_raw_area(out)
        residual = if force_bisection
            area = out.complement ? out.original_moments[1] - raw_area : raw_area
            area - target_area
        elseif out.complement
            (out.original_moments[1] - target_area) - raw_area
        else
            raw_area - target_area
        end
        derivative = _parabolic_buffer_shift_derivative(out)
        if !force_bisection && abs(residual) ≤ tolerance &&
           derivative > zero(derivative) &&
           abs(residual) ≤ derivative * shift_tolerance
            return s
        elseif residual < zero(residual)
            lower = s
        else
            upper = s
        end
        upper - lower ≤ width_tolerance && return (lower + upper) / 2
        if force_bisection || abs(residual) ≤ tolerance ||
           !(derivative > zero(derivative))
            s = (lower + upper) / 2
        else
            candidate = s - residual / derivative
            s = lower < candidate < upper ? candidate : (lower + upper) / 2
        end
    end
    return (lower + upper) / 2
end

function _parabola_with_area(θ::Real, curvature::Quantity, area::Quantity, c::Cell,
    origin::Point; workspace::Workspace=Workspace(c), guess=nothing)
    return _parabola_with_area(θ, curvature, area, c, origin, guess, workspace)
end

@inline function _parabola_with_area(θ::Real, curvature::Quantity,
    area::Quantity, c::Cell, origin::Point, guess, workspace::Workspace)
    𝛈 = angle_to_normal(θ)
    shift = _parabolic_shift(c, 𝛈, curvature, origin, area, guess, workspace)
    return Parabola(𝛈, shift, curvature, origin)
end
