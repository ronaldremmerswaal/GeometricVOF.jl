# Donating region of a face.
#
# A vertical face is swept backwards over one time step with the velocities of
# its two vertices. The donating region is computed without and with the `area`
# correction (which moves the midpoint of the upstream edge so that the region
# has a prescribed signed area), and the corrected region is clipped to a
# half-space representing the liquid. The script prints the areas and saves
# `donating_region.png` next to itself.
#
# Run with
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'
#     julia --project=examples examples/donating_region.jl

using CairoMakie
using GeometricVOF
using Meshes
using StaticArrays
using Unitful

xy(points) = [Point2f(ustrip(u"m", p.coords.x), ustrip(u"m", p.coords.y)) for p in collect(points)]

function main()
    face = Segment((0.0, 0.0), (0.0, 1.0))
    velocities = (u"m/s" * [1.0, 0.2], u"m/s" * [0.6, -0.1])
    dt = 0.4u"s"
    # Prescribed flux: the trapezoidal rule for the normal velocity times dt
    # and the face length (1 m), an exact value for a linear velocity field.
    flux = dt * (1.0u"m/s" + 0.6u"m/s") / 2 * 1u"m"

    plain = PolygonBuffer(eltype(face.vertices))
    donating_region!(plain, face, velocities, dt)
    corrected = PolygonBuffer(eltype(face.vertices))
    donating_region!(corrected, face, velocities, dt; area=flux)

    liquid = PlanarHS(SVector(cos(1.2), sin(1.2)), 0.55u"m")
    clipped = PolygonBuffer(eltype(face.vertices))
    intersect!(clipped, corrected, liquid)

    println("prescribed area:               ", flux)
    println("area without correction:       ", smeasure(plain), " (", nvertices(plain), " vertices)")
    println("area with correction:          ", smeasure(corrected), " (", nvertices(corrected), " vertices)")
    println("liquid part of corrected area: ", smeasure(clipped))

    fig = Figure(size=(600, 800), backgroundcolor=:white)
    ax = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="y [m]",
              xgridvisible=false, ygridvisible=false)
    poly!(ax, xy(vertices(clipped)); color=(:steelblue, 0.5), label="liquid part")
    poly!(ax, xy(vertices(plain)); color=:transparent, strokecolor=:gray40,
          strokewidth=1.5, linestyle=:dash, label="without correction")
    poly!(ax, xy(vertices(corrected)); color=:transparent, strokecolor=:orangered,
          strokewidth=2, label="with area correction")
    # Liquid boundary `normal ⋅ x = shift` over the plotted range.
    n, s = normal(liquid), ustrip(u"m", liquid.shift)
    xs = [-0.6, 0.2]
    lines!(ax, xs, (s .- n[1] .* xs) ./ n[2]; color=:steelblue, linewidth=1.5,
           label="liquid boundary")
    ends = xy(vertices(face))
    lines!(ax, ends; color=:black, linewidth=4, label="face")
    arrows!(ax, ends, [Vec2f(ustrip.(u"m/s", v) .* 0.2) for v in velocities];
            color=:black, arrowsize=12, label="vertex velocities (times 0.2 s)")
    limits!(ax, -0.6, 0.3, -0.2, 1.2)
    Legend(fig[2, 1], ax; orientation=:horizontal, nbanks=3, framevisible=false)
    save(joinpath(@__DIR__, "donating_region.png"), fig)
end

main()
