"""
    smeasure(p::PolyArea)

Return the signed area of the Meshes.jl `PolyArea` `p`, summing the signed
areas of its rings.
"""
function smeasure(p::PolyArea)
    if isempty(p.rings)
        z = zero(Meshes.lentype(typeof(p)))
        return zero(z * z)
    end
    M = zero(smeasure(first(p.rings).vertices))
    for ring ∈ p.rings
        M += smeasure(ring.vertices)
    end
    M
end

"""
    donating_region(face::Segment, velocities, dt; area=nothing)

Convenience form of `donating_region!` that allocates a `PolygonBuffer` and
returns the swept donating region as a Meshes `Ngon` (or `nothing` if fewer
than three vertices result). `velocities` is a pair of 2-vectors (tuple or
array) for the two vertices of `face`, `dt` is a time quantity, and `area`
optionally fixes the signed swept area.

# Examples
```julia
using GeometricVOF, Meshes, Unitful
face = Segment((0, 0), (0, 1))
velocities = (u"m/s" * [1.0, 0.0], u"m/s" * [1.0, 0.0])
dr = donating_region(face, velocities, 0.1u"s"; area=0.125u"m^2")
```
"""
function donating_region(s::Segment{𝔼{2}}, velo, dt::Quantity;
    area::Union{Nothing, Quantity}=nothing)
    out = PolygonBuffer(eltype(s.vertices))
    _to_ngon(donating_region!(out, s, velo, dt; area=area))
end

"""
    donating_region!(out::PolygonBuffer, face::Segment, velocities, dt;
                     area=nothing)

Compute the donating region swept by `face` over time step `dt` and store it in
`out`, returning `out`. `velocities` is a pair of 2-vectors (tuple or array) for
the two endpoints of `face`; `area::Union{Nothing,Quantity}=nothing` optionally
adjusts the swept polygon so its signed area equals `area` (otherwise no
correction is made).

# Examples
```julia
using GeometricVOF, Meshes, Unitful
face = Segment((0, 0), (0, 1))
velocities = (u"m/s" * [1.0, 0.0], u"m/s" * [1.0, 0.0])
out = PolygonBuffer(eltype(face.vertices))
donating_region!(out, face, velocities, 0.1u"s"; area=0.125u"m^2")
```
"""
function donating_region!(out::PolygonBuffer, s::Segment{𝔼{2}}, velo,
    dt::Quantity; area::Union{Nothing, Quantity}=nothing)

    v1, v2 = vertices(s)

    v1_pre = v1 - Vec(dt * velo[1][1], dt * velo[1][2])
    v2_pre = v2 - Vec(dt * velo[2][1], dt * velo[2][2])

    empty!(out)
    _push_vertex!(out, v1)
    _push_vertex!(out, v2)
    _push_vertex!(out, v2_pre)
    _push_vertex!(out, v1_pre)

    if !isnothing(area)
        s_pre = Segment(v1_pre, v2_pre)
        face_measure = Meshes.measure(s)
        swept_measure = Meshes.measure(s_pre)
        if ustrip(swept_measure) ≤
           16 * eps(float(typeof(ustrip(face_measure)))) * ustrip(face_measure)
            return out
        end
        𝛈 = _edge_normal(v1_pre, v2_pre)

        volume_err = smeasure(out) - area
        scaling = 2 * volume_err / swept_measure

        vmid_pre_x = (v1_pre.coords.x + v2_pre.coords.x) / 2 + 𝛈[1] * scaling
        vmid_pre_y = (v1_pre.coords.y + v2_pre.coords.y) / 2 + 𝛈[2] * scaling

        _ensure_capacity!(out, 5)
        out.vertices[4] = Point(vmid_pre_x, vmid_pre_y)
        _push_vertex!(out, v1_pre)
    end

    return out
end
