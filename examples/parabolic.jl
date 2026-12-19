# Parabolic reconstruction of a circle: LVIRA, PLVIRA and PROST.
#
# On a coarse Cartesian grid the interface of a circle is reconstructed in the
# partial cells of one quadrant with LVIRA (straight segments), PLVIRA (parabolic
# arcs with the exact curvature 1/R supplied) and PROST (parabolic arcs with the
# curvature fitted; requires `using Optim`). For every method the script prints
# the total area of the symmetric difference between the exact disc and the
# reconstructed liquid region in these cells, and saves `parabolic.png` next to
# this script.
#
# Run with
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'
#     julia --project=examples examples/parabolic.jl

using CairoMakie
using GeometricVOF
using Meshes
using Optim
using StaticArrays
using Unitful

const R = 0.3u"m"
const CENTER = (0.03u"m", -0.02u"m")
const N = 8
Φ(x, y) = (x - CENTER[1])^2 + (y - CENTER[2])^2 - R^2
inside_disc(x, y) = Φ(x, y) ≤ zero(Φ(x, y))

# Points of the interface `normal ⋅ (x - origin) = shift - κ/2 (tangent ⋅ (x - origin))²`
# (κ = 0 for a plane) that lie inside the convex, counter-clockwise `cell`.
interface(plane::PlanarHS) = (normal(plane), plane.shift, 0.0u"m^-1", Meshes.Point(0.0u"m", 0.0u"m"))
interface(curve::Parabola) = (normal(curve), curve.shift, curve.curvature, curve.origin)

function interface_points(region, cell; samples=200)
    n, s, κ, o = interface(region)
    t = SVector(-n[2], n[1])
    o = SVector(o.coords.x, o.coords.y)
    at(τ) = o + t * τ + n * (s - κ / 2 * τ^2)
    verts = [SVector(v.coords.x, v.coords.y) for v in collect(vertices(cell))]
    function inside(x)
        for k in eachindex(verts)
            a, b = verts[k], verts[mod1(k + 1, length(verts))]
            (b - a)[1] * (x - a)[2] - (b - a)[2] * (x - a)[1] < zero(a[1]^2) && return false
        end
        return true
    end
    center = sum(verts) / length(verts)
    τc = t ⋅ (center - o)
    width = 2 * maximum(v -> sqrt(sum(abs2, v - center)), verts)
    τs = range(τc - width, τc + width, 4samples)
    kept = findall(τ -> inside(at(τ)), τs)
    isempty(kept) && return Point2f[]
    # Refine both ends of the arc by bisection on the cell boundary.
    function boundary(τin, τout)
        for _ in 1:60
            τm = (τin + τout) / 2
            inside(at(τm)) ? (τin = τm) : (τout = τm)
        end
        return τin
    end
    τ1 = first(kept) > 1 ? boundary(τs[first(kept)], τs[first(kept)-1]) : τs[1]
    τ2 = last(kept) < length(τs) ? boundary(τs[last(kept)], τs[last(kept)+1]) : τs[end]
    return [Point2f(ustrip.(u"m", at(τ))...) for τ in range(τ1, τ2, samples)]
end

# Area of the symmetric difference between the exact disc and `region` in `cell`.
function disc_error(region, cell)
    both(x, y) = inside_disc(x, y) && distance(region, Meshes.Point(x, y)) ≤ zero(x)
    return smeasure(Φ, cell) + smeasure(region, cell) - 2 * smeasure(both, cell)
end

xy(points) = [Point2f(ustrip(u"m", p.coords.x), ustrip(u"m", p.coords.y)) for p in collect(points)]

function main()
    mesh = CartesianGrid((N, N), (-0.5, -0.5), (1 / N, 1 / N))
    workspace = Workspace(mesh[1])
    fractions = reshape([smeasure(Φ, c; workspace) / smeasure(c) for c in mesh], N, N)
    indices = LinearIndices((N, N))
    κ = 1 / R   # positive: the liquid (the disc) is convex

    fig = Figure(size=(700, 700), backgroundcolor=:white)
    ax = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="y [m]",
              xgridvisible=false, ygridvisible=false)
    for (index, cell) in enumerate(mesh)
        poly!(ax, xy(vertices(cell)); color=(:steelblue, 0.5 * fractions[index]),
              strokecolor=:gray60, strokewidth=0.75)
    end
    θ = range(0, 2π, 400)
    lines!(ax, ustrip(CENTER[1] .+ R .* cos.(θ)), ustrip(CENTER[2] .+ R .* sin.(θ));
           color=:black, linewidth=1, label="exact circle")

    errors = Dict(:lvira => 0.0u"m^2", :plvira => 0.0u"m^2", :prost => 0.0u"m^2")
    styles = Dict(:lvira => (:orangered, :solid, "LVIRA"), :plvira => (:seagreen, :solid, "PLVIRA"),
                  :prost => (:purple, :dash, "PROST"))
    labelled = Set{Symbol}()
    ncells = 0
    for j in 2:N-1, i in 2:N-1
        α = fractions[i, j]
        cell = mesh[i, j]
        c = centroid(cell)
        # Partial cells in the upper-right quadrant of the circle only.
        (0 < α < 1 && c.coords.x > CENTER[1] && c.coords.y > CENTER[2]) || continue
        ncells += 1
        stencil = view(mesh, vec(indices[i-1:i+1, j-1:j+1]))
        neighbours = view(fractions, i-1:i+1, j-1:j+1)
        g = SVector(fractions[i+1, j] - fractions[i-1, j], fractions[i, j+1] - fractions[i, j-1])
        guess = PlanarHS(-g / sqrt(g[1]^2 + g[2]^2), 0u"m")
        regions = (
            lvira = lvira(guess, α, cell, neighbours, stencil; workspace),
            plvira = plvira(guess, α, κ, cell, neighbours, stencil; workspace),
            prost = prost(guess, α, cell, neighbours, stencil; workspace),
        )
        println("cell ($i, $j): fitted PROST curvature = ", regions[:prost].curvature,
                ", exact curvature = ", κ)
        for (name, region) in pairs(regions)
            errors[name] += disc_error(region, cell)
            colour, style, label = styles[name]
            lines!(ax, interface_points(region, cell); color=colour, linestyle=style, linewidth=2.5,
                   label=name in labelled ? nothing : label)
            push!(labelled, name)
        end
    end
    println("symmetric difference with the exact disc over $ncells cells:")
    for name in (:lvira, :plvira, :prost)
        println("  ", rpad(styles[name][3], 7), errors[name])
    end
    limits!(ax, -0.05, 0.4, -0.1, 0.35)
    axislegend(ax; position=:lb)
    save(joinpath(@__DIR__, "parabolic.png"), fig)
end

main()
