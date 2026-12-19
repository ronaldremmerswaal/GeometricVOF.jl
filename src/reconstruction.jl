"""
    lvira(initial::PlanarHS, fraction, cell, neighbor_fractions, neighbor_cells;
          areas=nothing, xatol=√eps(), maxiters=25, step_max=0.5, workspace)

Reconstruct a planar interface in the convex, counter-clockwise `cell` with
LVIRA from a volume fraction `fraction` strictly between 0 and 1 and neighbor
fractions `neighbor_fractions` over `neighbor_cells` (an indexable collection
of cells). `areas` are the neighbor cell areas, computed into the workspace
when `nothing`; `xatol` is the angle tolerance, `maxiters` and `step_max` bound
the one-dimensional search, and a reusable `workspace::Workspace` makes cell
loops allocation-free.

# Examples
```julia
using GeometricVOF, Meshes, StaticArrays, Unitful
mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
truth = PlanarHS(SVector(cos(0.73), sin(0.73)), 0.12u"m")
fractions = [smeasure(truth, c) / smeasure(c) for c in mesh]
guess = PlanarHS(SVector(1.0, 0.0), 0u"m")
plane = lvira(guess, fractions[5], mesh[5], fractions, view(mesh, 1:9))
```
"""
function lvira(p0::PlanarHS{2}, α_central::Real, c_central::Cell,
    αs::AbstractArray{<:Real}, cs;
    areas::Union{Nothing,AbstractArray}=nothing,
    xatol::Real=√eps(typeof(float(α_central))),
    maxiters::Integer=25,
    step_max::Real=.5,
    workspace::Workspace=Workspace(c_central),
)
    _validate_reconstruction_inputs(α_central, αs, cs, areas)
    _gather_stencil!(workspace, cs, areas)
    ref_vol = smeasure(c_central) * α_central

    wrapped_costfun(θ::Real) = _lvira_costfun(
        PlanarHS(θ, ref_vol, c_central; workspace=workspace),
        αs, workspace, c_central)

    θ0 = GeometricVOF.normal_to_angle(p0.𝛈)
    θ = brent_min(wrapped_costfun, θ0; xatol=xatol, maxiters=maxiters, step_max=step_max)

    return PlanarHS(θ, ref_vol, c_central; workspace=workspace)
end

function _validate_reconstruction_inputs(α_central, αs, cs, areas)
    zero(α_central) < α_central < one(α_central) || throw(DomainError(α_central,
        "LVIRA reconstruction requires a volume fraction strictly between zero and one"))
    _validate_stencil_lengths(αs, cs, areas)
    return nothing
end

function _validate_stencil_lengths(αs, cs, areas)
    n = length(cs)
    length(αs) == n || throw(DimensionMismatch(
        "neighbor fractions, cells, and cell areas must have the same length"))
    if !isnothing(areas) && length(areas) != n
        throw(DimensionMismatch(
            "neighbor fractions, cells, and cell areas must have the same length"))
    end
    return nothing
end

function _gather_stencil!(workspace::Workspace, cells, areas)
    n = length(cells)
    offsets = workspace.stencil_offsets
    length(offsets) < n + 1 && resize!(offsets, n + 1)
    total = 0
    @inbounds offsets[1] = 1
    for k in 1:n
        c = cells[k]
        total += length(_vertices(c))
        @inbounds offsets[k + 1] = total + 1
    end
    stencil_vertices = workspace.stencil_vertices
    resize!(stencil_vertices, total)
    stencil_areas = workspace.stencil_areas
    resize!(stencil_areas, n)
    pos = 1
    for k in 1:n
        c = cells[k]
        verts = _vertices(c)
        nverts = length(verts)
        @inbounds for index in 1:nverts
            stencil_vertices[pos] = verts[index]
            pos += 1
        end
        if isnothing(areas)
            stencil_areas[k] = smeasure(c)
        else
            stencil_areas[k] = areas[k]
        end
    end
    return workspace
end

function _lvira_costfun(p::PlanarHS{2}, αs, workspace::Workspace, c_central::Cell)
    err  = 0.0
    derr = 0.0
    clip = workspace.clip

    intersect!(clip, c_central, p)

    tangent = SVector(-p.𝛈[2], p.𝛈[1])
    if clip.interface_index > 0
        # Centroid of the central interface edge — computed inline to avoid Segment/centroid allocs
        ci1 = clip.vertices[clip.interface_index]
        ci2 = clip.vertices[mod1(clip.interface_index + 1, clip.nr_verts)]
        dshift = tangent[1] * (ci1.coords.x + ci2.coords.x) / 2 +
                 tangent[2] * (ci1.coords.y + ci2.coords.y) / 2  # tangent ⋅ centroid(c_iface)
    else
        # A clip without an interface face does not determine the shift derivative.
        dshift = zero(tangent[1] * p.shift)
    end

    stencil_vertices = workspace.stencil_vertices
    offsets = workspace.stencil_offsets
    stencil_areas = workspace.stencil_areas
    for (k, α) in enumerate(αs)
        c = view(stencil_vertices, offsets[k]:offsets[k + 1] - 1)
        cmeas = stencil_areas[k]
        intersect!(clip, c, p)
        ω = 1 / (α * (1 - α) + 1E-2)
        if clip.nr_verts < 3
            # A wholly excluded cell has clipped fraction 0, so its error is -α.
            err += ω * α^2
            continue
        end
        err_local = smeasure(clip) / cmeas - α

        # If clip.interface_index == 0 then there is no interface inside this cell
        if clip.interface_index > 0
            iv1 = clip.vertices[clip.interface_index]
            iv2 = clip.vertices[mod1(clip.interface_index + 1, clip.nr_verts)]
            idx = iv2.coords.x - iv1.coords.x
            idy = iv2.coords.y - iv1.coords.y
            iface_area = sqrt(idx^2 + idy^2)   # ≡ Meshes.measure(Segment(iv1,iv2))
            iface_cx   = (iv1.coords.x + iv2.coords.x) / 2
            iface_cy   = (iv1.coords.y + iv2.coords.y) / 2

            derr_local = iface_area * (dshift - (tangent[1] * iface_cx + tangent[2] * iface_cy))
            derr += 2ω * err_local * derr_local / cmeas
        end

        err += ω * err_local^2
    end

    return err, derr
end

@inline function _validate_fraction(α)
    zero(α) < α < one(α) || throw(DomainError(α,
        "interface reconstruction requires a volume fraction strictly between zero and one"))
    return nothing
end

function _parabolic_monomials(poly::ParabolicPolygonBuffer)
    p = poly.curve
    τ0 = zero(p.shift)
    i0 = zero(τ0)
    i1 = zero(τ0^2)
    i2 = zero(τ0^3)
    i3 = zero(τ0^4)
    i4 = zero(τ0^5)
    i5 = zero(τ0^6)
    @inbounds for index in 1:poly.nr_verts
        poly.parabolic_faces[index] || continue
        v1 = poly.vertices[index]
        v2 = poly.vertices[mod1(index + 1, poly.nr_verts)]
        τ1 = -p.𝛈[2] * (v1.coords.x - p.origin.coords.x) + p.𝛈[1] * (v1.coords.y - p.origin.coords.y)
        τ2 = -p.𝛈[2] * (v2.coords.x - p.origin.coords.x) + p.𝛈[1] * (v2.coords.y - p.origin.coords.y)
        i0 += τ2 - τ1
        i1 += (τ2^2 - τ1^2) / 2
        i2 += (τ2^3 - τ1^3) / 3
        i3 += (τ2^4 - τ1^4) / 4
        i4 += (τ2^5 - τ1^5) / 5
        i5 += (τ2^6 - τ1^6) / 6
    end
    return i0, i1, i2, i3, i4, i5
end

function _parabolic_shift_derivatives(poly::ParabolicPolygonBuffer)
    i0, i1, i2, i3, _, _ = _parabolic_monomials(poly)
    p = poly.curve
    i0 == zero(i0) && return zero(p.shift), zero(p.shift^2)
    raw_angle = (i1 - i1 * p.shift * p.curvature + i3 * p.curvature^2 / 2) / i0
    curvature = i2 / (2i0)
    return poly.complement ? -raw_angle : raw_angle, curvature
end

function _parabolic_volume_derivatives(poly::ParabolicPolygonBuffer, dshift_angle, dshift_curvature)
    i0, i1, i2, i3, _, _ = _parabolic_monomials(poly)
    p = poly.curve
    dshift = poly.complement ? -dshift_angle : dshift_angle
    raw_angle = i0 * dshift - i1 + i1 * p.shift * p.curvature - i3 * p.curvature^2 / 2
    curvature = i0 * dshift_curvature - i2 / 2
    return poly.complement ? -raw_angle : raw_angle, curvature
end

function _parabolic_first_moment_angle_derivative(poly::ParabolicPolygonBuffer, dshift_angle)
    i0, i1, i2, i3, i4, i5 = _parabolic_monomials(poly)
    p = poly.curve
    dshift = poly.complement ? -dshift_angle : dshift_angle
    dη = p.shift * dshift * i0 - p.shift * i1 + i3 * p.curvature / 2 -
        i2 * dshift * p.curvature / 2 + p.curvature *
        (i1 * p.shift^2 + i5 * p.curvature^2 / 4 - p.shift * p.curvature * i3)
    dτ = dshift * i1 - i2 + p.curvature * p.shift * i2 - i4 * p.curvature^2 / 2
    derivative = SVector(p.𝛈[1] * dη - p.𝛈[2] * dτ,
        p.𝛈[2] * dη + p.𝛈[1] * dτ)
    return poly.complement ? -derivative : derivative
end

function _planar_first_moment_angle_derivative(poly::PolygonBuffer, p::PlanarHS)
    poly.interface_index == 0 && return SVector(zero(p.shift^3), zero(p.shift^3))
    v1 = poly.vertices[poly.interface_index]
    v2 = poly.vertices[mod1(poly.interface_index + 1, poly.nr_verts)]
    τ1 = -p.𝛈[2] * v1.coords.x + p.𝛈[1] * v1.coords.y
    τ2 = -p.𝛈[2] * v2.coords.x + p.𝛈[1] * v2.coords.y
    i0 = τ2 - τ1
    i0 == zero(i0) && return SVector(zero(p.shift^3), zero(p.shift^3))
    i1 = (τ2^2 - τ1^2) / 2
    i2 = (τ2^3 - τ1^3) / 3
    dshift = i1 / i0
    dη = p.shift * dshift * i0 - p.shift * i1
    dτ = dshift * i1 - i2
    return SVector(p.𝛈[1] * dη - p.𝛈[2] * dτ,
        p.𝛈[2] * dη + p.𝛈[1] * dτ)
end

"""
    mof(initial::PlanarHS, fraction, first_moment, cell; workspace, xatol=√eps(),
        maxiters=25, step_max=0.5)

Reconstruct a planar interface in `cell` from a volume fraction strictly
between 0 and 1 and the liquid `first_moment` (global `∫ x dA`, not its
centroid). The returned `PlanarHS` has the requested liquid volume and
minimizes the Euclidean first-moment mismatch; `xatol` is the angle tolerance,
`maxiters` and `step_max` bound the search, and `workspace::Workspace` is
reusable scratch storage.

# Examples
```julia
using GeometricVOF, Meshes, StaticArrays, Unitful
cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
truth = PlanarHS(SVector(cos(0.7), sin(0.7)), 0.55u"m")
α = smeasure(truth, cell) / smeasure(cell)
plane = mof(PlanarHS(SVector(1.0, 0.0), 0u"m"), α, moments(truth, cell)[2], cell)
```
"""
function mof(p0::PlanarHS{2}, α::Real, first_moment, c::Cell;
    workspace::Workspace=Workspace(c),
    xatol::Real=√eps(typeof(float(α))),
    maxiters::Integer=25,
    step_max::Real=.5,
)
    _validate_fraction(α)
    cell_area = abs(smeasure(c))
    target_area = α * cell_area
    moment_scale = cell_area * sqrt(cell_area)
    cost_and_derivative(θ) = begin
        p = PlanarHS(θ, target_area, c; workspace=workspace)
        clip = workspace.clip
        intersect!(clip, c, p)
        _, reconstructed_moment = moments(clip)
        difference = (reconstructed_moment - first_moment) / moment_scale
        derivative = _planar_first_moment_angle_derivative(clip, p) / moment_scale
        return sum(abs2, difference), 2 * dot(difference, derivative)
    end
    θ = brent_min(cost_and_derivative, normal_to_angle(p0.𝛈);
        xatol=xatol, maxiters=maxiters, step_max=step_max)
    return PlanarHS(θ, target_area, c; workspace=workspace)
end

"""
    pmof(initial::PlanarHS, fraction, first_moment, curvature, cell;
         origin=centroid(cell), workspace, xatol=√eps(), maxiters=25, step_max=0.5)

Parabolic MOF (PMOF) reconstruction in `cell` from a volume fraction strictly
between 0 and 1, the global liquid `first_moment`, and a supplied `curvature`
(inverse-length units; as in the restricted `Q²_κ` method volume fraction and
first moment alone do not fix its sign). `origin` sets the local parabolic
coordinate frame and defaults to the cell centroid; `workspace::Workspace` is
reusable scratch storage and `xatol`, `maxiters`, `step_max` control the angle
search.
"""
function pmof(p0::PlanarHS{2}, α::Real, first_moment, curvature::Quantity, c::Cell;
    origin::Point=_cell_centroid(c),
    workspace::Workspace=Workspace(c),
    xatol::Real=√eps(typeof(float(α))),
    maxiters::Integer=25,
    step_max::Real=.5,
)
    _validate_fraction(α)
    cell_area = abs(smeasure(c))
    target_area = α * cell_area
    moment_scale = cell_area * sqrt(cell_area)
    θ0 = normal_to_angle(p0.𝛈)
    out = workspace.parabolic
    cache = _reset_parabolic_shift_cache!(workspace).parabolic_shift
    cost_and_derivative(θ) = begin
        p = _parabola_with_area(θ, curvature, target_area, c, origin,
            _cached_shift_guess(cache), workspace)
        intersect!(out, c, p)
        _, reconstructed_moment = moments(out)
        difference = (reconstructed_moment - first_moment) / moment_scale
        dshift_angle, _ = _parabolic_shift_derivatives(out)
        derivative = _parabolic_first_moment_angle_derivative(out, dshift_angle) / moment_scale
        _set_parabolic_shift_cache!(workspace, p.shift)
        return sum(abs2, difference), 2 * dot(difference, derivative)
    end
    θ = brent_min(cost_and_derivative, θ0;
        xatol=xatol, maxiters=maxiters, step_max=step_max)
    return _parabola_with_area(θ, curvature, target_area, c, origin,
        _cached_shift_guess(cache), workspace)
end

function _parabolic_lvira_costfun(p::Parabola, fractions, central::Cell,
    workspace::Workspace)
    out = workspace.parabolic
    intersect!(out, central, p)
    dshift_angle, dshift_curvature = _parabolic_shift_derivatives(out)
    stencil_areas = workspace.stencil_areas
    cost = zero(smeasure(out) / stencil_areas[1])
    dangle = zero(cost)
    central_vertices = _vertices(central)
    dcurvature = zero(cost * central_vertices[1].coords.x)
    stencil_vertices = workspace.stencil_vertices
    offsets = workspace.stencil_offsets
    @inbounds for (k, α) in enumerate(fractions)
        c = view(stencil_vertices, offsets[k]:offsets[k + 1] - 1)
        area = stencil_areas[k]
        intersect!(out, c, p)
        error = smeasure(out) / area - α
        weight = 1 / (α * (1 - α) + 1e-2)
        cost += weight * error^2
        dvolume_angle, dvolume_curvature = _parabolic_volume_derivatives(out,
            dshift_angle, dshift_curvature)
        dangle += 2 * weight * error * dvolume_angle / area
        dcurvature += 2 * weight * error * dvolume_curvature / area
    end
    return cost, dangle, dcurvature
end

"""
    plvira(initial::PlanarHS, fraction, curvature, cell, neighbor_fractions,
           neighbor_cells; areas=nothing, origin=centroid(cell), xatol=√eps(),
           maxiters=25, step_max=0.5, workspace)

Parabolic LVIRA (PLVIRA) reconstruction in `cell` with a supplied `curvature`
(inverse-length units), a central volume fraction strictly between 0 and 1,
and neighbor fractions over `neighbor_cells`, enforcing the central cell
fraction exactly. `areas` are neighbor cell areas computed into the workspace
when `nothing`; `origin` sets the local frame (default cell centroid); `xatol`,
`maxiters`, `step_max` control the search and `workspace::Workspace` is
reusable scratch storage.
"""
function plvira(p0::PlanarHS{2}, α::Real, curvature::Quantity, c::Cell,
    αs::AbstractArray{<:Real}, cs;
    areas::Union{Nothing,AbstractArray}=nothing,
    origin::Point=_cell_centroid(c),
    workspace::Workspace=Workspace(c),
    xatol::Real=√eps(typeof(float(α))),
    maxiters::Integer=25,
    step_max::Real=.5,
)
    _validate_fraction(α)
    _validate_stencil_lengths(αs, cs, areas)
    _gather_stencil!(workspace, cs, areas)
    target_area = α * smeasure(c)
    θ0 = normal_to_angle(p0.𝛈)
    cache = _reset_parabolic_shift_cache!(workspace).parabolic_shift
    cost_and_derivative(θ) = begin
        p = _parabola_with_area(θ, curvature, target_area, c, origin,
            _cached_shift_guess(cache), workspace)
        cost, derivative, _ = _parabolic_lvira_costfun(p, αs, c, workspace)
        _set_parabolic_shift_cache!(workspace, p.shift)
        return cost, derivative
    end
    θ = brent_min(cost_and_derivative, θ0;
        xatol=xatol, maxiters=maxiters, step_max=step_max)
    return _parabola_with_area(θ, curvature, target_area, c, origin,
        _cached_shift_guess(cache), workspace)
end

"""
    prost(initial::PlanarHS, fraction, cell, neighbor_fractions, neighbor_cells;
          curvature_bounds=(-8/√A, 8/√A), areas=nothing, origin=centroid(cell),
          maxiters=100, workspace)

Full quadratic (`Q²`) parabolic reconstruction in `cell` from a central volume
fraction strictly between 0 and 1 and neighbor fractions over
`neighbor_cells`. PROST jointly searches the normal and curvature minimizing
the LVIRA volume mismatch; it first runs unconstrained L-BFGS and falls back to
bounded L-BFGS when that run does not converge or its curvature lies outside
`curvature_bounds`; `using
Optim` must be run first (otherwise this function throws an `ArgumentError`). `curvature_bounds` are physical inverse-length bounds
(default `±8/√A` with `A = smeasure(cell)`); `areas` are neighbor cell areas
computed into the workspace when `nothing`; `origin` defaults to the cell
centroid; `maxiters` limits Optim iterations and `workspace::Workspace` is
reusable scratch storage.

# Examples
```julia
using GeometricVOF, Meshes, StaticArrays, Unitful, Optim
mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
truth = Parabola(SVector(0.0, 1.0), 0.1u"m", -0.5u"m^-1", Point(0u"m", 0u"m"))
fractions = [smeasure(truth, c) / smeasure(c) for c in mesh]
guess = PlanarHS(SVector(1.0, 0.0), 0u"m")
curve = prost(guess, fractions[5], mesh[5], fractions, view(mesh, 1:9);
              curvature_bounds=(-1u"m^-1", 1u"m^-1"))
```
"""
function prost end

function prost(args...; kwargs...)
    isnothing(Base.get_extension(@__MODULE__, :GeometricVOFOptimExt)) &&
        throw(ArgumentError("prost needs Optim.jl: run `using Optim` first"))
    throw(MethodError(prost, args))
end
