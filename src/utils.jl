struct _NegatedLevelSet{F}
    f::F
end

@inline function (neg::_NegatedLevelSet)(x, y)
    value = neg.f(x, y)
    return value isa Bool ? !value : -value
end

"""
    symmetric_difference(Φ, p::PlanarHS, cell; nref=8, workspace)
    symmetric_difference(p1::PlanarHS, p2::PlanarHS, cell; workspace)

Return the area (squared length units) of the symmetric difference inside the
convex, counter-clockwise `cell` between two regions: either the level set `Φ`
and the half-space `p`, or the half-spaces `p1` and `p2`. For real-valued `Φ`,
`Φ(x, y) ≤ 0` is inside; for a Boolean predicate, `true` is inside. `nref` is
the number of edge subdivisions used for the level-set area and `workspace` is
reusable scratch storage.

# Examples
```julia
using GeometricVOF, Meshes, StaticArrays, Unitful
cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
p1 = PlanarHS(SVector(0.0, 1.0), 0.5u"m")
p2 = PlanarHS(SVector(0.0, 1.0), 0.4u"m")
symmetric_difference(p1, p2, cell)   # 0.1 m²
```
"""
function symmetric_difference(Φ::F, p::PlanarHS{2}, c::Cell;
    nref::Int=8,
    workspace::Workspace=Workspace(c),
) where {F}
    clip = workspace.clip
    M = _zero_area(_point_type(c))

    intersect!(clip, c, complement(p))
    if clip.nr_verts ≥ 3
        M += abs(smeasure(Φ, vertices(clip); nref=nref, workspace=workspace))
    end

    intersect!(clip, c, p)
    if clip.nr_verts ≥ 3
        M += abs(smeasure(_NegatedLevelSet(Φ), vertices(clip);
            nref=nref, workspace=workspace))
    end

    return M
end

function _symmetric_difference(p1::PlanarHS{2}, p2::PlanarHS{2}, c::Cell,
    workspace::Workspace)
    clip = workspace.clip
    scratch = workspace.scratch
    M = _zero_area(_point_type(c))

    intersect!(clip, c, complement(p1))
    if clip.nr_verts ≥ 3
        intersect!(scratch, clip, p2)
        M += abs(smeasure(scratch))
    end

    intersect!(clip, c, p1)
    if clip.nr_verts ≥ 3
        intersect!(scratch, clip, complement(p2))
        M += abs(smeasure(scratch))
    end

    return M
end

function symmetric_difference(p1::PlanarHS{2}, p2::PlanarHS{2}, c::Cell;
    workspace::Workspace=Workspace(c))
    return _symmetric_difference(p1, p2, c, workspace)
end

function symmetric_difference(p1::PlanarHS{2}, p2::PlanarHS{2}, c::Ngon;
    workspace::Workspace=Workspace(c))
    return _symmetric_difference(p1, p2, c, workspace)
end

"""
    moments(cell_or_buffer)
    moments(region, cell; workspace)

Return `(area, first_moment)` for a polygon cell or buffer or for the part of
the convex, counter-clockwise `cell` where `region` (`PlanarHS` or `Parabola`)
is liquid. `area` is the signed area and `first_moment` is the global first
moment `∫ x dA` in global coordinates (not relative to the centroid), with
units of area times length. `workspace::Workspace` is reusable scratch storage.

# Examples
```julia
using GeometricVOF, Meshes, Unitful
cell = Triangle((0, 0), (1, 0), (0, 1))
area, moment = moments(cell)   # (0.5 m², [1/6, 1/6] m³)
```
"""
function moments(c::Cell)
    verts = _vertices(c)
    if isempty(verts)
        fallback = _zero_moments(_point_type(c))
    else
        x = verts[1].coords.x
        y = verts[1].coords.y
        fallback = (zero(x * y), SVector(zero(x^2 * y), zero(x * y^2)))
    end
    return _polygon_moments(verts, length(verts), fallback)
end

"""
    second_moments(cell_or_buffer, origin::Point)

Return `(area, first_moment, second_moment)` for a planar polygon cell or buffer
relative to `origin`: `area = ∫ dA`, `first_moment = ∫ (x - origin) dA` as an
`SVector{2}`, and `second_moment = ∫ (x - origin)(x - origin)ᵀ dA` as a
symmetric `SMatrix{2,2}`. Results carry area, length-cubed and length-to-the-
fourth units. The sign follows the vertex order, as for `smeasure`: all three
are negative for clockwise input. A polygon with fewer than three vertices
returns zeros of the appropriate types. A `ParabolicPolygonBuffer` is accepted
only when it has no parabolic face and is not a complement; otherwise an
`ArgumentError` is thrown.

# Examples
```julia
using GeometricVOF, Meshes, StaticArrays, Unitful
cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
origin = Point(0.5, 0.5)
area, first, second = second_moments(cell, origin)
# area = 1.0 m², first ≈ [0, 0] m³, second = diag(1/12, 1/12) m⁴
```
"""
function second_moments(c::Cell, origin::Point)
    verts = _vertices(c)
    if isempty(verts)
        fallback = _zero_second_moments(_point_type(c), origin)
    else
        fallback = _second_moments_fallback(@inbounds(verts[1]), origin)
    end
    return _polygon_second_moments(verts, length(verts), origin, fallback)
end

second_moments(::Tuple{}, origin::Point) = _zero_second_moments(origin)

angle_to_normal(θ::Number) = SVector{2}(cos(θ), sin(θ))
normal_to_angle(𝛈::AbstractVector) = atan(𝛈[2], 𝛈[1])
