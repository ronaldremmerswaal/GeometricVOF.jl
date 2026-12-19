struct _NegatedLevelSet{F}
    f::F
end

@inline function (neg::_NegatedLevelSet)(x, y)
    value = neg.f(x, y)
    return value isa Bool ? !value : -value
end

"""
    symmetric_difference(Φ, p, c; nref, workspace)

Computes the area of the symmetric difference between the level set Φ and the halfspace
defined by `p` within `c`. I.e. the following symmetric difference is computed
    {𝐱 ∈ c | Φ(𝐱) ≤ 0} Δ {𝐱 ∈ c | p.𝛈 ⋅ 𝐱 - p.shift ≤ 0}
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

"""
    symmetric_difference(p1, p2, c; workspace)

Computes the area of the symmetric difference between the halfspace defined by p1 and p2
within c. I.e. the following symmetric difference is computed
    {𝐱 ∈ c | p1.𝛈 ⋅ 𝐱 - p1.shift ≤ 0} Δ {𝐱 ∈ c | p2.𝛈 ⋅ 𝐱 - p2.shift ≤ 0}
"""
function symmetric_difference(p1::PlanarHS{2}, p2::PlanarHS{2}, c::Cell;
    workspace::Workspace=Workspace(c))
    return _symmetric_difference(p1, p2, c, workspace)
end

function symmetric_difference(p1::PlanarHS{2}, p2::PlanarHS{2}, c::Ngon;
    workspace::Workspace=Workspace(c))
    return _symmetric_difference(p1, p2, c, workspace)
end

"""
    moments(c)

Zeroth and first order moments of a polygonal `c`.

# Examples
```julia-repl
julia> poly = Triangle((0, 0), (1, 0), (0, 1))
julia> moments(poly)
(0.5 m^2, [0.16666666666666666 m^3, 0.16666666666666666 m^3])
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

angle_to_normal(θ::Number) = SVector{2}(cos(θ), sin(θ))
normal_to_angle(𝛈::AbstractVector) = atan(𝛈[2], 𝛈[1])
