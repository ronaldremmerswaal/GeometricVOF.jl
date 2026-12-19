# LVIRA reconstruction of a circle on a Cartesian grid.
#
# Volume fractions are computed from a level set, a planar interface is
# reconstructed with LVIRA in every partial cell (reusing one `Workspace`), and
# the total symmetric-difference error between the exact circle and the
# reconstruction is printed for two resolutions. The figure of the coarse grid
# is saved as `reconstruction.png` next to this script.
#
# Run with
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'
#     julia --project=examples examples/reconstruction.jl

using CairoMakie
using GeometricVOF
using Meshes
using StaticArrays
using Unitful

const R = 0.3u"m"
const CENTER = (0.03u"m", -0.02u"m")
Φ(x, y) = (x - CENTER[1])^2 + (y - CENTER[2])^2 - R^2

grid(N) = CartesianGrid((N, N), (-0.5, -0.5), (1 / N, 1 / N))

"""
Reconstruct the interface in every partial interior cell of an `N × N` grid.
Returns the grid, the volume fractions, a dictionary of reconstructed planes
and the total symmetric-difference area.
"""
function reconstruct(N)
    mesh = grid(N)
    workspace = Workspace(mesh[1])
    fractions = [smeasure(Φ, cell; workspace) / smeasure(cell) for cell in mesh]
    fractions = reshape(fractions, N, N)
    indices = LinearIndices((N, N))
    planes = Dict{Tuple{Int,Int},PlanarHS}()
    error = 0.0u"m^2"
    for j in 2:N-1, i in 2:N-1
        α = fractions[i, j]
        0 < α < 1 || continue
        # Initial guess: normal along minus the central-difference gradient of α.
        g = SVector(fractions[i+1, j] - fractions[i-1, j],
                    fractions[i, j+1] - fractions[i, j-1])
        guess = PlanarHS(-g / sqrt(g[1]^2 + g[2]^2), 0u"m")
        stencil = view(mesh, vec(indices[i-1:i+1, j-1:j+1]))
        plane = lvira(guess, α, mesh[i, j], view(fractions, i-1:i+1, j-1:j+1),
                      stencil; workspace)
        planes[(i, j)] = plane
        error += symmetric_difference(Φ, plane, mesh[i, j]; workspace)
    end
    return mesh, fractions, planes, error
end

# Plain `Point2f` coordinates (in metres) of a collection of Meshes points.
xy(points) = [Point2f(ustrip(u"m", p.coords.x), ustrip(u"m", p.coords.y)) for p in collect(points)]

# Endpoints of the line `normal ⋅ x = shift` inside a convex cell: the edge of
# the clipped polygon that lies on the line.
function segment(plane, cell)
    clipped = intersect(cell, plane)
    isnothing(clipped) && return nothing
    on_line = [p for p in vertices(clipped)
               if abs(ustrip(distance(plane, p))) < 1e-10]
    length(on_line) == 2 ? xy(on_line) : nothing
end

function plot_reconstruction(mesh, fractions, planes)
    fig = Figure(size=(700, 700), backgroundcolor=:white)
    ax = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="y [m]",
              xgridvisible=false, ygridvisible=false)
    for (index, cell) in enumerate(mesh)
        poly!(ax, xy(vertices(cell)); color=(:steelblue, 0.6 * fractions[index]),
              strokecolor=:gray70, strokewidth=0.5)
    end
    θ = range(0, 2π, 400)
    lines!(ax, ustrip(CENTER[1] .+ R .* cos.(θ)), ustrip(CENTER[2] .+ R .* sin.(θ));
           color=:black, linewidth=1, label="exact circle")
    first_segment = true
    for ((i, j), plane) in planes
        seg = segment(plane, mesh[i, j])
        isnothing(seg) && continue
        lines!(ax, seg; color=:orangered, linewidth=2.5,
               label=first_segment ? "LVIRA" : nothing)
        first_segment = false
    end
    axislegend(ax; position=:rt)
    return fig
end

errors = Float64[]
for N in (16, 32)
    mesh, fractions, planes, error = reconstruct(N)
    push!(errors, ustrip(u"m^2", error))
    println("N = $N: $(length(planes)) interface cells, symmetric difference = $error")
    if N == 16
        save(joinpath(@__DIR__, "reconstruction.png"), plot_reconstruction(mesh, fractions, planes))
    end
end
println("observed order = ", log2(errors[1] / errors[2]))
