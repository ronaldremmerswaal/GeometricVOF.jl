# GeometricVOF.jl

[![CI](https://github.com/ronaldremmerswaal/GeometricVOF.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/ronaldremmerswaal/GeometricVOF.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Documentation](https://github.com/ronaldremmerswaal/GeometricVOF.jl/actions/workflows/Documentation.yml/badge.svg?branch=main)](https://github.com/ronaldremmerswaal/GeometricVOF.jl/actions/workflows/Documentation.yml?query=branch%3Amain)
[![Docs: dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://ronaldremmerswaal.github.io/GeometricVOF.jl/dev/)
[![Codecov](https://codecov.io/gh/ronaldremmerswaal/GeometricVOF.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/ronaldremmerswaal/GeometricVOF.jl)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

![A three-lobed interface on an 8 by 8 grid with cells shaded by volume fraction. Left: the interface reconstructed with LVIRA as one straight segment per cell. Right: the interface reconstructed with PROST as one parabolic arc per cell. The exact interface is drawn as a thin black line in both panels.](docs/src/assets/hero.png)

GeometricVOF.jl provides the geometric operations of two-dimensional
volume-of-fluid (VOF) methods on convex, counter-clockwise polygonal cells from
[Meshes.jl](https://github.com/JuliaGeometry/Meshes.jl): clipping by straight
and parabolic interfaces, areas and first moments, volume fractions from level
sets, interface reconstruction (LVIRA, MOF, PLVIRA, PMOF and PROST) and
donating regions for geometric advection. Coordinates, lengths, areas and
moments carry [Unitful.jl](https://github.com/PainterQubits/Unitful.jl) units.
The in-place and workspace-taking functions (clipping into buffers, areas,
moments, `shift`, level-set areas, the symmetric difference, `donating_region!`
and all reconstructions except `prost`) perform no heap allocations once their
`Workspace` or buffers are warmed; `test/allocations.jl` checks this.

The figure above is produced by [`examples/hero.jl`](examples/hero.jl).

## Installation

The package is not registered. Install it from GitHub:

```text
julia> using Pkg
julia> Pkg.add(url="https://github.com/ronaldremmerswaal/GeometricVOF.jl")
```

`prost` additionally requires [Optim.jl](https://github.com/JuliaNLSolvers/Optim.jl)
to be loaded (`using Optim`).

## Quick start

```julia
using GeometricVOF, Meshes, StaticArrays, Unitful

# Volume fractions of a disc of radius 0.3 m on a 16 × 16 grid.
disc(x, y) = x^2 + y^2 - (0.3u"m")^2
mesh = CartesianGrid((16, 16), (-0.5, -0.5), (1 / 16, 1 / 16))
workspace = Workspace(mesh[1])
fractions = reshape([smeasure(disc, c; workspace) / smeasure(c) for c in mesh], 16, 16)

# LVIRA reconstruction in one partial cell from its 3 × 3 neighbourhood.
i, j = 13, 8
stencil = view(mesh, vec(LinearIndices((16, 16))[i-1:i+1, j-1:j+1]))
guess = PlanarHS(SVector(1.0, 0.0), 0u"m")
plane = lvira(guess, fractions[i, j], mesh[i, j], view(fractions, i-1:i+1, j-1:j+1),
              stencil; workspace)
mismatch = symmetric_difference(disc, plane, mesh[i, j]; workspace)   # area in m²
```

## Clipping, areas and moments

A `PlanarHS(normal, shift)` represents the half-space `normal ⋅ x ≤ shift`.
Cells are convex and counter-clockwise. `smeasure` gives signed areas of cells
and clipped regions, `intersect` returns the clipped `Ngon` (or `nothing` when
empty), and `shift` inverts clipped area to a plane offset. Pass a warmed
`Workspace` to reuse scratch storage in a loop:

```julia
using GeometricVOF, Meshes, StaticArrays, Unitful

cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
interface = PlanarHS(SVector(1.0, 0.0), 0.4u"m")   # x ≤ 0.4 m
liquid_area = smeasure(interface, cell)              # 0.4 m²
liquid = intersect(cell, interface)                  # Ngon, or nothing when empty

# Invert clipped area to a plane offset for an arbitrary normal.
n = SVector(cos(0.61), sin(0.61))
offset = shift(cell, n, 0.25u"m^2")
plane = PlanarHS(n, offset)

# Reuse one Workspace in a loop; a warmed workspace does not allocate.
workspace = Workspace(cell)
areas = [smeasure(interface, cell; workspace=workspace) for _ in 1:3]
```

`normal(region)`, `complement(region)`, and `distance(region, point)` expose
the geometry of `PlanarHS` and `Parabola` regions. `moments` returns the signed
area and the global first moment `∫ x dA`, not a centroid. `second_moments(cell,
origin)` returns the area, first moment and second moment about a given origin.

For in-place clipping, use `PolygonBuffer` and `intersect!`:

```julia
using GeometricVOF, Meshes, StaticArrays, Unitful

cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
interface = PlanarHS(SVector(1.0, 0.0), 0.4u"m")
out = PolygonBuffer(cell)
scratch = PolygonBuffer(cell)
intersect!(out, cell, interface)
area = smeasure(out)

# Clip one polygon against another convex clipper.
triangle = Triangle((0, 0), (1, 0), (0, 1))
clipper = Quadrangle((0.2, 0.2), (0.8, 0.2), (0.8, 0.8), (0.2, 0.8))
intersect!(out, triangle, clipper; scratch=scratch)
```

Buffers grow on demand, so steady-state calls do not allocate.

## Interface reconstruction

`lvira` reconstructs a planar interface from a central volume fraction
(strictly inside `(0, 1)`) and a stencil of neighbour fractions. The stencil is
any indexable collection of cells. Pass `areas=` to reuse precomputed
neighbour areas. `mof` uses a volume fraction and the global liquid first
moment:

```julia
using GeometricVOF, Meshes, StaticArrays, Unitful

mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
truth = PlanarHS(SVector(cos(0.73), sin(0.73)), 0.12u"m")
fractions = [smeasure(truth, cell) / smeasure(cell) for cell in mesh]
stencil = view(mesh, 1:9)
cell_areas = smeasure.(stencil)
central = mesh[5]
guess = PlanarHS(SVector(cos(1.2), sin(1.2)), 0u"m")

plane = lvira(guess, fractions[5], central, fractions, stencil;
              areas=cell_areas)

cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
truth = PlanarHS(SVector(cos(0.7), sin(0.7)), 0.55u"m")
fraction = smeasure(truth, cell) / smeasure(cell)
first_moment = moments(truth, cell)[2]
plane = mof(PlanarHS(SVector(1.0, 0.0), 0u"m"), fraction, first_moment, cell)
```

## Parabolic interfaces

`Parabola(normal, shift, curvature, origin)` represents the liquid side of
`normal ⋅ (x - origin) - shift + curvature/2 * (tangent ⋅ (x - origin))^2 ≤ 0`
with unit `normal` and `tangent = (-normal[2], normal[1])`. Parabolic clipping
returns a `ParabolicPolygonBuffer` whose marked arc faces make `smeasure` and
`moments` exact without tessellating the curve. `pmof` and `plvira` take a
supplied curvature, while `prost` jointly searches normal and curvature using
Optim.jl and therefore requires `using Optim` first:

```julia
using GeometricVOF, Meshes, StaticArrays, Unitful, Optim

cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
origin = Point(0u"m", 0u"m")
curve = Parabola(SVector(0.0, 1.0), 0.4u"m", -0.4u"m^-1", origin)
area, moment = moments(curve, cell)

fraction = area / smeasure(cell)
pmof_curve = pmof(PlanarHS(SVector(1.0, 0.0), 0u"m"), fraction, moment,
                  -0.4u"m^-1", cell; origin=origin)

mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
stencil_curve = Parabola(SVector(0.0, 1.0), 0.1u"m", -0.5u"m^-1", origin)
fractions = [smeasure(stencil_curve, c) / smeasure(c) for c in mesh]
areas = smeasure.(view(mesh, 1:9))
stencil = view(mesh, 1:9)
plvira_curve = plvira(PlanarHS(SVector(1.0, 0.0), 0u"m"), fractions[5],
                      -0.5u"m^-1", mesh[5], fractions, stencil;
                      areas=areas, origin=origin)
prost_curve = prost(PlanarHS(SVector(1.0, 0.0), 0u"m"), fractions[5],
                    mesh[5], fractions, stencil;
                    areas=areas, origin=origin,
                    curvature_bounds=(-1u"m^-1", 1u"m^-1"), maxiters=50)
```

Without `using Optim`, `prost` still exists but throws an `ArgumentError`
asking you to load Optim.jl.

## Level-set initialisation

`smeasure(Φ, cell)` computes the area of `{x ∈ cell | Φ(x, y) ≤ 0}` for a
real-valued `Φ` (unitless or with any units), or of `{x ∈ cell | Φ(x, y) == true}`
for a Boolean predicate. `nref`, `maxdepth`, and a reusable `workspace` control
the integration. Features that do not cross any of the `nref` subdivision
points of the cell edges, such as a drop strictly inside one cell, are not
detected.

```julia
using GeometricVOF, Meshes, Unitful

cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
R = 0.6u"m"
Φ(x, y) = x^2 + y^2 - R^2
area = smeasure(Φ, cell; nref=8, maxdepth=4)        # π R² / 4
Φbool(x, y) = x^2 + y^2 ≤ R^2
bool_area = smeasure(Φbool, cell)
```

`symmetric_difference` measures the mismatch between a level set and a
half-space, or between two half-spaces, inside a cell.

## Donating regions

`donating_region` and `donating_region!` sweep a face with vertex velocities
over a time step; the optional `area` keyword adjusts the swept polygon to a
prescribed signed area:

```julia
using GeometricVOF, Meshes, Unitful

face = Segment((0, 0), (0, 1))
velocities = (u"m/s" * [1.0, 0.0], u"m/s" * [1.0, 0.0])
dt = 0.1u"s"

donating = donating_region(face, velocities, dt; area=0.125u"m^2")
out = PolygonBuffer(eltype(face.vertices))
donating_region!(out, face, velocities, dt; area=0.125u"m^2")
swept_area = smeasure(out)
```

## Performance

Pass a warmed `Workspace` as the `workspace=` keyword and the call does not
allocate; reuse the same `PolygonBuffer` outputs and scratch buffers. (`prost`
is the exception: it delegates to Optim.jl and allocates.) A `Workspace` owns
mutable buffers, so use one workspace per task or chunk and never share it
between concurrently running tasks.

```julia
using GeometricVOF, Meshes, StaticArrays, Unitful
cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
hs = PlanarHS(0.61, 0.25u"m^2", cell)
workspace = Workspace(cell)
for _ in 1:3
    smeasure(hs, cell; workspace=workspace)
end
```

The benchmark suite covers planar and parabolic clipping, moments,
area-to-shift inversion, and all reconstruction APIs:

```sh
julia --project=benchmark -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmark benchmark/benchmarks.jl
```

See [benchmark/README.md](benchmark/README.md) for comparison guidance.

## Documentation

The [documentation](https://ronaldremmerswaal.github.io/GeometricVOF.jl/dev/) has
the following pages:

- [Home](https://ronaldremmerswaal.github.io/GeometricVOF.jl/dev/): overview, installation and quick start.
- [Tutorial](https://ronaldremmerswaal.github.io/GeometricVOF.jl/dev/tutorial/): conventions, clipping, areas, moments, `shift`, level-set areas, the symmetric difference and donating regions.
- [Interface reconstruction](https://ronaldremmerswaal.github.io/GeometricVOF.jl/dev/reconstruction/): LVIRA, MOF, PLVIRA, PMOF and PROST, and a comparison on a circle.
- [Performance](https://ronaldremmerswaal.github.io/GeometricVOF.jl/dev/performance/): workspaces, allocation checks, threads, the Optim.jl extension and precompilation.
- [API reference](https://ronaldremmerswaal.github.io/GeometricVOF.jl/dev/api/): the docstrings of all exported names.

## Examples

The scripts in [`examples/`](examples) run without a display and save a PNG
figure next to themselves. Run them with

```sh
julia --project=examples -e 'using Pkg; Pkg.instantiate()'
julia --project=examples examples/reconstruction.jl
```

- [`reconstruction.jl`](examples/reconstruction.jl): LVIRA reconstruction of a circle on a Cartesian grid, with the symmetric-difference error on two grids.
- [`parabolic.jl`](examples/parabolic.jl): LVIRA, PLVIRA and PROST compared on a circle.
- [`donating_region.jl`](examples/donating_region.jl): the donating region of a face with and without the area correction, and its liquid part.
- [`hero.jl`](examples/hero.jl): the figure at the top of this page.

## Related packages

- [MimeticFV.jl](https://github.com/ronaldremmerswaal/MimeticFV.jl): a finite-volume package built on GeometricVOF.jl.
- [piecewise_parabolic_vof](https://github.com/ronaldremmerswaal/piecewise_parabolic_vof): the author's Fortran implementation of the parabolic intersection algorithm.

## References

The parabolic intersection algorithm and the PLVIRA and PMOF methods follow

- R. A. Remmerswaal and A. E. P. Veldman, *Parabolic interface reconstruction
  for 2D volume of fluid methods*, [arXiv:2111.09627](https://arxiv.org/abs/2111.09627) (2021).
