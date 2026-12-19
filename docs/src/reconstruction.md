# Interface reconstruction

A VOF method stores, per cell, the liquid volume fraction ``\alpha = |L \cap C| / |C|``
(and, for moment-of-fluid methods, the liquid first moment). Interface
reconstruction finds, in every cell with ``0 < \alpha < 1``, a region bounded by
a line or a parabola that has exactly the liquid area ``\alpha |C|`` of the cell
and fits the data of the cell or its neighbours. The package provides five
methods:

| Method | Interface | Data used | Unknowns |
|:-------|:----------|:----------|:---------|
| [`lvira`](@ref) | line | fractions of a stencil of cells | angle of the normal |
| [`mof`](@ref) | line | fraction and first moment of the cell | angle of the normal |
| [`plvira`](@ref) | parabola, curvature given | fractions of a stencil of cells | angle of the normal |
| [`pmof`](@ref) | parabola, curvature given | fraction and first moment of the cell | angle of the normal |
| [`prost`](@ref) | parabola | fractions of a stencil of cells | angle and curvature |

In every method the shift is not a free unknown: for each trial normal (and
curvature) it is computed such that the central cell contains exactly the
liquid area ``\alpha |C|``. The fraction of the central cell must lie strictly
between 0 and 1; otherwise a `DomainError` is thrown.

All methods take an initial `PlanarHS` whose normal is the starting point of the
search (its shift is ignored), and they return a `PlanarHS` (LVIRA, MOF) or a
`Parabola` (PLVIRA, PMOF, PROST).

## What each method minimises

**LVIRA** (least-squares volume-of-fluid interface reconstruction algorithm)
minimises over the angle ``\theta`` of the normal the weighted error in the
neighbouring volume fractions,
```math
E(\theta) = \sum_k w_k \left(\frac{|C_k \cap H(\theta)|}{|C_k|} - \alpha_k\right)^2,
\qquad w_k = \frac{1}{\alpha_k (1 - \alpha_k) + 10^{-2}},
```
where ``H(\theta)`` is the half-space extended from the central cell over the
stencil cells ``C_k``. The weights emphasise cells that are nearly empty or
nearly full. The one-dimensional minimisation uses the derivative of ``E``.
LVIRA reproduces a straight interface exactly.

**MOF** (moment of fluid) uses no neighbours. It minimises the Euclidean norm
of the difference between the first moment of the reconstructed liquid region
and the given liquid first moment ``\int_{L \cap C} x \, dA`` of the cell.

**PLVIRA** and **PMOF** are LVIRA and MOF with the half-space replaced by a
parabola of a given curvature ``\kappa`` (for example from a height function
or a level set). As for MOF, fraction and first moment alone do not determine
the sign of the curvature, which is why PMOF takes it as input.

**PROST** (parabolic reconstruction of surface tension) minimises the LVIRA
error ``E`` over both the angle and the curvature with a bounded quasi-Newton
method (L-BFGS from Optim.jl, with the analytic gradient). The curvature is
restricted to `curvature_bounds`, by default ``\pm 8/\sqrt{|C|}``. PROST needs
`using Optim`; without it the call throws an `ArgumentError`.

Which method to use depends on the data that are available. LVIRA and PROST need
only volume fractions, and so suit a VOF method that advects volume fractions.
MOF and PMOF need the first moment of each cell, but no neighbours, and so
resolve features as small as one cell. The parabolic methods are more accurate
than the planar ones for curved interfaces, as the comparison below shows. PROST
searches over two unknowns and every evaluation of ``E`` clips the whole
stencil. Unlike the other four methods, whose warmed calls are allocation-free
(checked by the test suite), it allocates memory inside Optim.jl; see
[Performance](performance.md).

## Stencils and precomputed areas

The neighbour data of LVIRA, PLVIRA and PROST are two collections of equal
length: `neighbor_fractions` (any `AbstractArray` of real numbers) and
`neighbor_cells` (any indexable collection of cells: a view of a Meshes.jl grid,
a `Vector` of `Ngon`s, a vector of point vectors, ...). The stencil may contain
the central cell; its term in ``E`` vanishes. The keyword `areas` passes the
cell areas when they are known, so that they are not recomputed.

The example below reconstructs a straight interface on a 3 × 3 block of square
cells, and on the triangles obtained by splitting each square along a diagonal.
In both cases LVIRA recovers the exact normal up to the angle tolerance
`xatol` (default ``\sqrt{\varepsilon}`` of the fraction type).

```@example stencil
using GeometricVOF, Meshes, StaticArrays, Unitful

truth = PlanarHS(SVector(cos(0.73), sin(0.73)), 0.12u"m")
guess = PlanarHS(SVector(1.0, 0.0), 0u"m")

# Squares: a view of a Cartesian grid, with precomputed cell areas.
mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
fractions = [smeasure(truth, c) / smeasure(c) for c in mesh]
stencil = view(mesh, 1:9)
plane = lvira(guess, fractions[5], mesh[5], fractions, stencil; areas=smeasure.(stencil))
println("squares:   normal = ", Tuple(normal(plane)), ", exact = ", Tuple(normal(truth)))

# Triangles: a plain vector of cells.
triangles = Triangle[]
for square in mesh
    a, b, c, d = vertices(square)
    push!(triangles, Triangle(a, b, c), Triangle(a, c, d))
end
tfractions = [smeasure(truth, t) / smeasure(t) for t in triangles]
central = findfirst(f -> 0 < f < 1, tfractions)
plane = lvira(guess, tfractions[central], triangles[central], tfractions, triangles)
println("triangles: normal = ", Tuple(normal(plane)))
```

A `Workspace` passed as `workspace=` holds all scratch storage of a
reconstruction, including the gathered stencil; see [Performance](performance.md).

## First moments: MOF and PMOF

```@example moments
using GeometricVOF, Meshes, StaticArrays, Unitful

cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
truth = PlanarHS(SVector(cos(0.7), sin(0.7)), 0.55u"m")
fraction = smeasure(truth, cell) / smeasure(cell)
first_moment = moments(truth, cell)[2]
plane = mof(PlanarHS(SVector(1.0, 0.0), 0u"m"), fraction, first_moment, cell)
println("MOF normal:  ", Tuple(normal(plane)), ", exact: ", Tuple(normal(truth)))

# PMOF recovers a parabola from its area and first moment when the curvature is known.
origin = Meshes.Point(0.5u"m", 0.5u"m")
curve = Parabola(SVector(0.0, 1.0), 0.1u"m", 2.0u"m^-1", origin)
area, moment = moments(curve, cell)
fit = pmof(PlanarHS(SVector(1.0, 0.0), 0u"m"), area / smeasure(cell), moment,
           2.0u"m^-1", cell; origin=origin)
println("PMOF normal: ", Tuple(normal(fit)), ", shift: ", fit.shift,
        ", exact: ", Tuple(normal(curve)), ", ", curve.shift)
```

## Comparison on a circle

The following example reconstructs a circle of radius 0.3 m on an 8 × 8 grid in
the partial cells of one quadrant. PLVIRA receives the exact curvature
``1/R``; PROST fits it. The printed errors are the areas of the symmetric
difference between the exact disc and the reconstructed liquid region, summed
over these cells.

```@example circle
using CairoMakie, GeometricVOF, Meshes, Optim, StaticArrays, Unitful

R = 0.3u"m"
Φ(x, y) = x^2 + y^2 - R^2
N = 8
mesh = CartesianGrid((N, N), (-0.5, -0.5), (1 / N, 1 / N))
workspace = Workspace(mesh[1])
fractions = reshape([smeasure(Φ, c; workspace) / smeasure(c) for c in mesh], N, N)
indices = LinearIndices((N, N))

# Area of the symmetric difference between the disc and `region` in `cell`.
function disc_error(region, cell)
    both(x, y) = Φ(x, y) ≤ zero(R^2) && distance(region, Meshes.Point(x, y)) ≤ zero(R)
    return smeasure(Φ, cell) + smeasure(region, cell) - 2 * smeasure(both, cell)
end

# Points of the interface of `region` inside a square `cell`, for plotting.
function interface_points(region, cell)
    lo, hi = extrema(cell)
    xs = range(ustrip(lo.coords.x), ustrip(hi.coords.x), 400)
    ys = range(ustrip(lo.coords.y), ustrip(hi.coords.y), 400)
    level(x, y) = ustrip(distance(region, Meshes.Point(x * u"m", y * u"m")))
    return xs, ys, [level(x, y) for x in xs, y in ys]
end

errors = Dict("LVIRA" => 0.0u"m^2", "PLVIRA" => 0.0u"m^2", "PROST" => 0.0u"m^2")
colours = Dict("LVIRA" => :orangered, "PLVIRA" => :seagreen, "PROST" => :purple)
styles = Dict("LVIRA" => :solid, "PLVIRA" => :solid, "PROST" => :dash)
fig = Figure(size=(600, 600), backgroundcolor=:white)
ax = Axis(fig[1, 1]; aspect=DataAspect(), xgridvisible=false, ygridvisible=false,
          xlabel="x [m]", ylabel="y [m]")
for (index, cell) in enumerate(mesh)
    lo, hi = extrema(cell)
    poly!(ax, Rect2f(ustrip(lo.coords.x), ustrip(lo.coords.y), 1 / N, 1 / N);
          color=(:steelblue, 0.5 * fractions[index]), strokecolor=:gray60, strokewidth=0.75)
end
θ = range(0, π / 2, 200)
lines!(ax, 0.3 .* cos.(θ), 0.3 .* sin.(θ); color=:black, linewidth=1)
for j in 2:N-1, i in 2:N-1
    α = fractions[i, j]
    c = centroid(mesh[i, j])
    (0 < α < 1 && c.coords.x > 0u"m" && c.coords.y > 0u"m") || continue
    cell = mesh[i, j]
    stencil = view(mesh, vec(indices[i-1:i+1, j-1:j+1]))
    neighbours = view(fractions, i-1:i+1, j-1:j+1)
    guess = PlanarHS(SVector(ustrip(c.coords.x), ustrip(c.coords.y)), 0u"m")
    regions = ("LVIRA" => lvira(guess, α, cell, neighbours, stencil; workspace),
               "PLVIRA" => plvira(guess, α, 1 / R, cell, neighbours, stencil; workspace),
               "PROST" => prost(guess, α, cell, neighbours, stencil; workspace))
    for (name, region) in regions
        errors[name] += disc_error(region, cell)
        contour!(ax, interface_points(region, cell)...; levels=[0.0],
                 color=colours[name], linestyle=styles[name], linewidth=2.5)
    end
end
for name in ("LVIRA", "PLVIRA", "PROST")
    println(rpad(name, 7), errors[name])
end
labels = ["LVIRA", "PLVIRA", "PROST"]
Legend(fig[1, 2], [LineElement(color=colours[n], linestyle=styles[n], linewidth=2.5) for n in labels],
       labels; framevisible=false)
limits!(ax, 0, 0.375, 0, 0.375)
save("circle.png", fig)
nothing # hide
```

![Reconstructions of a quarter circle with LVIRA (straight segments), PLVIRA and PROST (parabolic arcs) on an 8 by 8 grid](circle.png)

The initial guess here is the outward radial direction at the cell centroid.
In a VOF code without such knowledge, a gradient estimate of the volume
fraction field (as in `examples/reconstruction.jl`) serves the same purpose.

## References

The parabolic intersection algorithm and the PLVIRA and PMOF methods follow
R. A. Remmerswaal and A. E. P. Veldman, *Parabolic interface reconstruction for
2D volume of fluid methods*, [arXiv:2111.09627](https://arxiv.org/abs/2111.09627)
(2021).
