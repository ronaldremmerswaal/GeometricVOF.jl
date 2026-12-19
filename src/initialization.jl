const DEFAULT_GL_DATA = gausslegendre(16)

@inline _eval_levelset(Φ, p) = Φ(p.coords.x, p.coords.y)

@inline _levelset_kind(::Bool) = Val(true)
@inline _levelset_kind(::Any) = Val(false)

@inline _strip_levelset(value, ::Type{T}) where {T<:AbstractFloat} =
    convert(T, ustrip(value))

@inline function _levelset_inside(::Val{true}, Φ, p)
    return _eval_levelset(Φ, p)
end

@inline function _levelset_inside(::Val{false}, Φ, p)
    value = _eval_levelset(Φ, p)
    return value ≤ zero(value)
end

@inline _edge_point(v1::Point, v2::Point, s) = v1 + (v2 - v1) * s

@inline _levelset_xtol(::Type{T}) where {T<:AbstractFloat} = 4 * eps(T)

function _edge_root(::Val{false}, Φ, v1::Point, v2::Point,
    ::Bool, ::Bool, ::Type{T}) where {T<:AbstractFloat}
    f1 = _strip_levelset(_eval_levelset(Φ, v1), T)
    f2 = _strip_levelset(_eval_levelset(Φ, v2), T)
    f1 == zero(T) && return zero(T)
    f2 == zero(T) && return one(T)
    g(s) = _strip_levelset(_eval_levelset(Φ, _edge_point(v1, v2, s)), T)
    return _brent_zero(g, zero(T), one(T), f1, f2;
        xatol=_levelset_xtol(T), maxiters=100)
end

function _edge_root(::Val{true}, Φ, v1::Point, v2::Point,
    inside_v1::Bool, ::Bool, ::Type{T}) where {T<:AbstractFloat}
    g(s) = _eval_levelset(Φ, _edge_point(v1, v2, s))
    return _bisect(g, zero(T), one(T), inside_v1; maxiters=100)
end

function _hf_root(::Val{false}, Φl, oneη::T, ::Type{T}) where {T<:AbstractFloat}
    a = -oneη
    b = oneη
    fa = _strip_levelset(Φl(a), T)
    fb = _strip_levelset(Φl(b), T)
    fa == zero(T) && return a, true
    fb == zero(T) && return b, true
    if (fa < zero(T) && fb > zero(T)) || (fa > zero(T) && fb < zero(T))
        g(η) = _strip_levelset(Φl(η), T)
        root = _brent_zero(g, a, b, fa, fb;
            xatol=_levelset_xtol(T), maxiters=100)
        return root, true
    end
    return zero(T), false
end

function _hf_root(::Val{true}, Φl, oneη::T, ::Type{T}) where {T<:AbstractFloat}
    a = -oneη
    b = oneη
    pa = Φl(a)::Bool
    pb = Φl(b)::Bool
    pa == pb && return zero(T), false
    g(η) = Φl(η)::Bool
    return _bisect(g, a, b, pa; maxiters=100), true
end

"""
    smeasure(Φ, cell; nref=8, maxdepth=4, workspace)

Return the area (squared coordinate units) of the reference phase inside the
convex, counter-clockwise `cell`: `{x ∈ cell | Φ(x, y) ≤ 0}` for real-valued
`Φ` (unitless or with any units) and `{x ∈ cell | Φ(x, y) == true}` for a Boolean
predicate. `nref` is the number of edge subdivisions used to detect crossings,
`maxdepth` bounds recursive triangle subdivision for under-resolved
interfaces, and `workspace::Workspace` is reusable scratch storage. Between
crossings the interface is integrated as a height function over the chord using
a 16-point Gauss–Legendre rule, accurate to round-off when the radius of
curvature is at least about the cell size. Features that do not cross any
refined edge node (for example a bubble strictly inside a single cell) are not
detected.
"""
function smeasure(Φ::F, c::Cell;
    nref::Int=8,
    maxdepth::Int=4,
    workspace::Workspace=Workspace(c),
) where {F}
    p = _vertices(c)[1]
    kind = _levelset_kind(_eval_levelset(Φ, p))
    return _smeasure(Φ, c, nref, workspace, maxdepth, 0, kind)
end

function _smeasure(Φ::F, c::Cell, nref::Int, workspace::Workspace{P,T},
    maxdepth::Int, depth::Int, kind::Val,
) where {F, P, T}
    ref_c = workspace.refined
    refine_edges!(ref_c, c; nref=nref)

    inside = workspace.inside
    nrefverts = ref_c.nr_verts
    length(inside) < nrefverts && resize!(inside, nrefverts)
    all_inside = true
    none_inside = true
    @inbounds for i in 1:nrefverts
        is_inside = _levelset_inside(kind, Φ, ref_c.vertices[i])
        inside[i] = is_inside
        all_inside &= is_inside
        none_inside &= !is_inside
    end

    if all_inside
        return smeasure(ref_c)
    elseif none_inside
        return zero(smeasure(ref_c))
    end

    ngon_approx!(workspace, Φ, kind)
    approx = workspace.approx
    M = smeasure(approx)
    Mmax = smeasure(c)
    Tlen = typeof(ustrip(Mmax))
    tol = 64 * eps(Tlen) * abs(Mmax)
    degenerate = abs(M) ≤ tol
    Mcorr = zero(M)
    hf_ok = true
    hf_edge = workspace.hf_edge
    @inbounds for edx in 1:approx.nr_verts
        if hf_edge[edx]
            # We correct the measure M for each edge which is actually a height-function
            v1 = approx.vertices[edx]
            v2 = approx.vertices[mod1(edx + 1, approx.nr_verts)]

            correction, ok = hf_measure(Φ, kind, v1, v2)
            Mcorr += correction
            hf_ok &= ok
        end
    end

    result = M + Mcorr
    trustworthy = hf_ok &&
        !(degenerate && !iszero(Mcorr)) &&
        result ≥ -tol && result ≤ Mmax + tol

    if trustworthy
        return result
    end

    if depth ≥ maxdepth
        return clamp(result, zero(result), Mmax)
    end

    # Use the parent's own vertices: the recursion below reuses workspace.refined.
    vs = _vertices(c)
    n = length(vs)
    offset = zero(vs[1] - vs[1])
    @inbounds for vdx in 2:n
        offset += vs[vdx] - vs[1]
    end
    centroid = vs[1] + offset / n

    total = zero(M)
    @inbounds for vdx in 1:n
        triangle = (centroid, vs[vdx], vs[mod1(vdx + 1, n)])
        total += _smeasure(Φ, triangle, nref, workspace, maxdepth, depth + 1, kind)
    end
    return total
end

function ngon_approx!(workspace::Workspace{P,T}, Φ::F, kind::Val) where {P, T, F}
    ref_c = workspace.refined
    approx = workspace.approx
    inside = workspace.inside
    nref = ref_c.nr_verts

    needed = 0
    @inbounds for vdx in 1:nref
        ndx = mod1(vdx + 1, nref)
        inside[vdx] && (needed += 1)
        if inside[vdx] != inside[ndx]
            needed += 1
        end
    end
    _ensure_capacity!(approx, needed)
    hf_edge = workspace.hf_edge
    length(hf_edge) < needed && resize!(hf_edge, needed)

    vdx = 0
    @inbounds for i in 1:nref
        if inside[i]
            vdx = i
            break
        end
    end

    verts = ref_c.vertices
    new_idx = 0
    @inbounds for _ in 1:nref
        ndx = mod1(vdx + 1, nref)

        if inside[vdx]
            new_idx += 1
            approx.vertices[new_idx] = verts[vdx]
            hf_edge[new_idx] = false
        end

        if inside[vdx] != inside[ndx]
            # Compute the new vertex
            v1 = verts[vdx]
            v2 = verts[ndx]
            s = _edge_root(kind, Φ, v1, v2, inside[vdx], inside[ndx], T)
            new_idx += 1
            approx.vertices[new_idx] = _edge_point(v1, v2, s)
            hf_edge[new_idx] = inside[vdx]
        end

        vdx = ndx
    end

    approx.nr_verts = new_idx
    return nothing
end

function hf_measure(Φ::F, kind::Val, v1::Point, v2::Point) where {F}
    𝛕 = v1 - v2
    h = norm(𝛕)
    T = typeof(ustrip(h))
    if h < 10 * eps(T) * oneunit(h)
        return zero(h * h), true
    end
    𝛈 = Vec(𝛕[2], -𝛕[1]) # Outward pointing normal (in hf direction)

    # The levelset function in local coordinates on τ ∈ [0, 1]
    oneη = one(T)
    τ_gl, weight_gl = DEFAULT_GL_DATA

    ans = zero(T)
    ok = true
    @inbounds for idx in eachindex(τ_gl)
        τ = (τ_gl[idx] + 1) / 2
        Φl(η) = _eval_levelset(Φ, v2 + τ * 𝛕 + η * 𝛈)
        value, node_ok = _hf_root(kind, Φl, oneη, T)
        ans += value * T(weight_gl[idx])
        ok &= node_ok
    end

    return -h^2 * ans / 2, ok
end

function refine_edges!(ref_c::PolygonBuffer, c::Cell; nref::Int=2)
    nref ≥ 1 || throw(ArgumentError(
        "Refinement nref (given by $nref) must be a positive integer"))

    vs = _vertices(c)
    nv = length(vs)
    needed = nref * nv
    _ensure_capacity!(ref_c, needed)

    new_idx = 0
    @inbounds for vdx in 1:nv
        ndx = mod1(vdx + 1, nv)

        v = vs[vdx]
        dir = vs[ndx] - v

        new_idx += 1
        ref_c.vertices[new_idx] = v
        for rdx = 1 : nref - 1
            new_idx += 1
            ref_c.vertices[new_idx] = v + (rdx / nref) * dir
        end
    end

    ref_c.nr_verts = new_idx
    ref_c.interface_index = 0

    return ref_c
end
