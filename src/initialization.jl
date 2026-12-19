
const DEFAULT_GL_DATA = gausslegendre(16)

"""
    M = smeasure(Φ::Function, c::Ngon)

Compute the measure M occupied by the reference phase. I.e. compute the measure of the set
    𝕊 = {𝐱 ∈ c | Φ(𝐱) ≤ 0},
or
    𝕊 = {𝐱 ∈ c | Φ(𝐱)}
if Φ is boolean.
The cell edges are subdivided `nref` times to detect crossings. Between crossings the
interface is integrated as a height function over the chord using a 16-point
Gauss–Legendre rule. Results are accurate to roundoff when the radius of curvature is at
least about the cell size. Under-resolved interfaces are handled by recursive subdivision
of the cell into triangles up to `maxdepth` levels. Features that do not cross any refined
edge node (for example a bubble strictly inside a single cell) are not detected.
"""
function smeasure(Φ::F, c::Ngon;
    nref::Int=8,
    workspaces=(StaticNgon(c, 2 * nref * length(c.vertices) + 2),
                StaticNgon(c, 2 * nref * length(c.vertices) + 2)),
    gl_data=DEFAULT_GL_DATA,
    maxdepth::Int=4,
) where {F}
    return _smeasure(Φ, c, nref, workspaces, gl_data, maxdepth, 0)
end

function _smeasure(Φ::F, c::Ngon, nref::Int, workspaces, gl_data, maxdepth::Int, depth::Int) where {F}
    Φp(p::Point) = Φ(p.coords.x, p.coords.y)
    T = typeof(Φp(c.vertices[1]))

    if T == Bool
        # Here Φ(𝐱) == true ⟺ 𝐱 ∈ 𝕊, and we must use bisection on a shifted function
        Method = Roots.Bisection
        Φrf(p) = .5 - Φp(p)
    else
        Method = Roots.Brent
        Φrf = Φp
    end

    ref_c, workspace = workspaces

    refine_edges!(ref_c, c, nref=nref)  # Optional step that allows for detection of multiple
                                    # intersections per edge

    Φverts = Φrf.(view(ref_c.vertices, 1:ref_c.nr_verts))
    inside_verts = Φverts .≤ zero(T)

    # Quick return for trivial cases
    if all(inside_verts)
        return smeasure(ref_c)
    elseif all(.!inside_verts)
        return zero(smeasure(ref_c))
    end

    workspace, edge_is_hf = ngon_approx!(workspace, Φrf, ref_c, inside_verts, Method)
    M = smeasure(workspace)
    Mmax = smeasure(c)
    degenerate = abs(M) ≤ 64 * eps(typeof(ustrip(Mmax))) * abs(Mmax)
    Mcorr = zero(M)
    hf_ok = true
    for edx = 1 : workspace.nr_verts
        if edge_is_hf[edx]
            # We correct the measure M for each edge which is actually a height-function
            v1 = workspace.vertices[edx]
            v2 = workspace.vertices[mod1(edx + 1, workspace.nr_verts)]

            correction, ok = hf_measure(Φrf, v1, v2, Method, gl_data)
            Mcorr += correction
            hf_ok &= ok
        end
    end

    result = M + Mcorr
    tol = 64 * eps(typeof(ustrip(Mmax))) * abs(Mmax)
    trustworthy = hf_ok &&
        !(degenerate && !iszero(Mcorr)) &&
        result ≥ -tol && result ≤ Mmax + tol

    if trustworthy
        return result
    end

    if depth ≥ maxdepth
        return clamp(result, zero(result), Mmax)
    end

    vs = vertices(c)
    n = length(vs)
    offset = zero(vs[1] - vs[1])
    for vdx = 2 : n
        offset += vs[vdx] - vs[1]
    end
    centroid = vs[1] + offset / n

    total = zero(M)
    for vdx = 1 : n
        triangle = Triangle(centroid, vs[vdx], vs[mod1(vdx + 1, n)])
        total += _smeasure(Φ, triangle, nref, workspaces, gl_data, maxdepth, depth + 1)
    end
    return total
end

function ngon_approx!(Φc_approx::StaticNgon{N}, Φ::F, c::StaticNgon, inside_verts::AbstractVector{Bool}, Method) where {N, F}
    verts = c.vertices

    needed = 0
    for vdx = 1 : c.nr_verts
        ndx = mod1(vdx + 1, c.nr_verts)
        inside_verts[vdx] && (needed += 1)
        if inside_verts[vdx] != inside_verts[ndx]
            needed += 1
        end
    end
    capacity(Φc_approx) ≥ needed || throw(ArgumentError(
        "StaticNgon capacity $(capacity(Φc_approx)) is too small; polygon approximation needs at least $needed vertices"))

    vdx = findfirst(inside_verts)

    edge_is_hf = MVector{N, Bool}(undef)

    new_idx = 0
    for _ = 1 : c.nr_verts
        ndx = mod1(vdx + 1, c.nr_verts)

        if inside_verts[vdx]
            new_idx += 1
            Φc_approx.vertices[new_idx] = verts[vdx]
            edge_is_hf[new_idx] = false
        end

        if inside_verts[vdx] != inside_verts[ndx]
            # Compute the new vertex
            v1 = verts[vdx]
            v2 = verts[ndx]
            v(s) = v1 + (v2 - v1) * s

            new_idx += 1
            Φc_approx.vertices[new_idx] = v(find_zero(Φ ∘ v, (0, 1), Method()))
            edge_is_hf[new_idx] = inside_verts[vdx]
        end

        vdx = ndx
    end

    Φc_approx.nr_verts = new_idx

    return Φc_approx, edge_is_hf
end

function hf_measure(Φ::F, v1::Point, v2::Point, Method, gl_data) where {F}
    𝛕 = v1 - v2
    h = norm(𝛕)
    if h < 10 * eps(typeof(ustrip(h))) * oneunit(h)
        return zero(h * h), true
    end
    𝛈 = Vec(𝛕[2], -𝛕[1]) # Outward pointing normal (in hf direction)

    # The levelset function in local coordinates on τ ∈ [0, 1]
    Φl(τ, η) = Φ(v2 + τ * 𝛕 + η * 𝛈)

    # For each τ, the value of the height-function results from solving a rootfinding problem.
    # Failure to bracket a root within the chord-scaled interval [-1, 1] marks the
    # correction as untrustworthy; the caller then subdivides the cell.
    oneη = one(ustrip(h))
    function hf(τ)
        f(η) = Φl(τ, η)
        try
            return find_zero(f, (-oneη, oneη), Method()), true
        catch err
            err isa ArgumentError || rethrow()
            return zero(oneη), false
        end
    end

    τ_gl, weight_gl = gl_data

    ans = zero(oneη)
    ok = true
    for (τ, weight) ∈ zip(τ_gl, weight_gl)
        value, node_ok = hf((τ + 1)/2)
        ans += value * weight
        ok &= node_ok
    end

    return -h^2 * ans / 2, ok
end

function refine_edges!(ref_c::StaticNgon, c::Ngon; nref::Int=2)
    nref ≥ 1 || throw(ArgumentError(
        "Refinement nref (given by $nref) must be a positive integer"))

    vs = vertices(c)
    needed = nref * length(vs)
    capacity(ref_c) ≥ needed || throw(ArgumentError(
        "StaticNgon capacity $(capacity(ref_c)) is too small; edge refinement needs at least $needed vertices"))

    new_idx = 0
    for vdx ∈ eachindex(vs)
        ndx = mod1(vdx + 1, length(vs))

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

    return ref_c
end
