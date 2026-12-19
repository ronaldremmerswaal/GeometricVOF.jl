# Hero image of the documentation and README: `docs/src/assets/hero.png`.
#
# A flower-shaped interface on a coarse 8 × 8 grid, reconstructed with LVIRA
# (left, straight segments) and PROST (right, parabolic arcs with fitted
# curvature). Cells are shaded by their volume fraction and the exact interface
# is drawn as a thin line. The script prints the number of interface cells.
#
# Run with
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'
#     julia --project=examples examples/hero.jl

using CairoMakie
using GeometricVOF
using Meshes
using Optim
using StaticArrays
using Unitful

const N = 8
const R0 = 0.28u"m"
radius(θ) = R0 * (1 + 0.15 * sin(3θ + 0.4))
Φ(x, y) = x^2 + y^2 - radius(atan(y, x))^2

const FILL = Makie.RGBf(0.27, 0.51, 0.71)          # steel blue
const RECON = Makie.RGBf(0.85, 0.33, 0.10)         # vermilion
const EXACT = Makie.RGBf(0.10, 0.10, 0.10)
const GRID = Makie.RGBf(0.62, 0.62, 0.62)

xy(points) = [Point2f(ustrip(u"m", p.coords.x), ustrip(u"m", p.coords.y)) for p in collect(points)]

interface(plane::PlanarHS) =
    (normal(plane), plane.shift, 0.0u"m^-1", Meshes.Point(0.0u"m", 0.0u"m"))
interface(curve::Parabola) = (normal(curve), curve.shift, curve.curvature, curve.origin)

# Points of the interface of `region` (a `PlanarHS` or a `Parabola`) inside the
# convex, counter-clockwise `cell`.
function interface_points(region, cell; samples=100)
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

function reconstruct(mesh, fractions)
    workspace = Workspace(mesh[1])
    indices = LinearIndices((N, N))
    planes, curves = [], []
    for j in 2:N-1, i in 2:N-1
        α = fractions[i, j]
        0 < α < 1 || continue
        cell = mesh[i, j]
        stencil = view(mesh, vec(indices[i-1:i+1, j-1:j+1]))
        neighbours = view(fractions, i-1:i+1, j-1:j+1)
        g = SVector(fractions[i+1, j] - fractions[i-1, j], fractions[i, j+1] - fractions[i, j-1])
        guess = PlanarHS(-g / sqrt(g[1]^2 + g[2]^2), 0u"m")
        plane = lvira(guess, α, cell, neighbours, stencil; workspace)
        push!(planes, (cell, plane))
        push!(curves, (cell, prost(plane, α, cell, neighbours, stencil; workspace)))
    end
    return planes, curves
end

function panel!(ax, mesh, fractions, reconstruction)
    for (index, cell) in enumerate(mesh)
        poly!(ax, xy(vertices(cell)); color=(FILL, 0.55 * fractions[index]),
              strokecolor=GRID, strokewidth=1)
    end
    θ = range(0, 2π, 721)
    r = ustrip.(u"m", radius.(θ))
    lines!(ax, r .* cos.(θ), r .* sin.(θ); color=EXACT, linewidth=1.2)
    for (cell, region) in reconstruction
        lines!(ax, interface_points(region, cell); color=RECON, linewidth=2.5,
               linecap=:round)
    end
    hidedecorations!(ax)
    hidespines!(ax)
    limits!(ax, -0.5, 0.5, -0.5, 0.5)
end

function main()
    mesh = CartesianGrid((N, N), (-0.5, -0.5), (1 / N, 1 / N))
    workspace = Workspace(mesh[1])
    fractions = reshape([smeasure(Φ, c; workspace) / smeasure(c) for c in mesh], N, N)
    planes, curves = reconstruct(mesh, fractions)
    println("interface cells: ", length(planes))

    fig = Figure(size=(800, 350), backgroundcolor=:white, figure_padding=10)
    left = Axis(fig[1, 1]; aspect=DataAspect(), backgroundcolor=:white)
    right = Axis(fig[1, 2]; aspect=DataAspect(), backgroundcolor=:white)
    panel!(left, mesh, fractions, planes)
    panel!(right, mesh, fractions, curves)
    colgap!(fig.layout, 30)
    path = joinpath(@__DIR__, "..", "docs", "src", "assets", "hero.png")
    mkpath(dirname(path))
    save(path, fig; px_per_unit=2)
    println("saved ", normpath(path))
end

main()
