# Tutorial

This page introduces the conventions of the package and its geometric
operations: clipping, areas and moments, the inverse problem of finding a
shift for a given area, level-set initialisation, the symmetric difference and
donating regions. Interface reconstruction has its own page,
[Interface reconstruction](reconstruction.md).

## Conventions

**Half-spaces.** `PlanarHS(normal, shift)` is the half-space
``\{x : n \cdot x \le s\}``. Its points are the *liquid* (reference phase) and
`normal` points out of the liquid. The normal is stored as an `SVector`; it is
not normalised by the constructor, so pass a unit vector when `shift` is to be
the signed distance of the plane to the origin. `distance(region, x)` is the
signed level-set value ``n \cdot x - s``, negative in the liquid.

**Parabolas.** `Parabola(normal, shift, curvature, origin)` is the region
``n \cdot (x - x_0) - s + \tfrac{\kappa}{2} (t \cdot (x - x_0))^2 \le 0`` with
unit normal ``n``, tangent ``t = (-n_2, n_1)``, origin ``x_0`` and curvature
``\kappa``. A positive curvature describes a convex liquid region, such as a
drop.

**Cells.** All functions that take a cell accept a convex polygon whose vertices
are ordered counter-clockwise, given as any of

- a Meshes.jl `Ngon` (`Triangle`, `Quadrangle`, ...), for example an element of
  a `CartesianGrid` or `SimpleMesh`;
- a [`PolygonBuffer`](@ref), the mutable polygon used for in-place results;
- an `AbstractVector` or a `Tuple` of Meshes.jl `Point`s.

Convexity and orientation are not checked. `smeasure` of a polygon returns the
*signed* area, which is negative for clockwise vertices.

**Units.** Meshes.jl stores coordinates with Unitful.jl units; a `Quadrangle`
built from plain numbers has coordinates in metres. Shifts are lengths,
curvatures are inverse lengths, areas are squared lengths and first moments are
cubed lengths, all in the units of the coordinates.

```@example conventions
using GeometricVOF, Meshes, StaticArrays, Unitful

square = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
points = [Meshes.Point(0.0u"cm", 0.0u"cm"), Meshes.Point(2.0u"cm", 0.0u"cm"),
          Meshes.Point(0.0u"cm", 2.0u"cm")]
println("square:                  ", smeasure(square))
println("triangle in cm:          ", smeasure(points))
println("clockwise vertex order:  ", smeasure(reverse(points)))
```

## Clipping and areas

`intersect(cell, region)` returns the liquid part of a cell. For a `PlanarHS` the
result is a Meshes.jl `Ngon`, or `nothing` when the cell lies entirely outside
the liquid. For a `Parabola` it is a [`ParabolicPolygonBuffer`](@ref): a
polygon some of whose edges are marked as parabolic arcs, so that `smeasure`
and `moments` of it are exact.

`smeasure(region, cell)` returns the liquid area directly, without building an
`Ngon`.

```@example clipping
using GeometricVOF, Meshes, StaticArrays, Unitful

cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
plane = PlanarHS(SVector(1.0, 0.0), 0.4u"m")         # x ≤ 0.4 m
println(intersect(cell, plane))
println("liquid area:      ", smeasure(plane, cell))
println("outside the cell: ", intersect(cell, PlanarHS(SVector(1.0, 0.0), -1.0u"m")))

curve = Parabola(SVector(0.0, 1.0), 0.5u"m", 1.0u"m^-1", Meshes.Point(0.5u"m", 0.0u"m"))
println("parabola area:    ", smeasure(curve, cell))
```

For the parabola above the liquid lies below
``y = 0.5 - (x - 0.5)^2 / 2``; its area in the unit square is
``0.5 - 1/24 \approx 0.4583`` m², which is the printed value.

In loops, clip into a preallocated [`PolygonBuffer`](@ref) with `intersect!`.
A buffer can itself be clipped again, and a polygon can be clipped by another
convex polygon:

```@example clipping
out = PolygonBuffer(cell)
intersect!(out, cell, plane)
println("vertices: ", nvertices(out), ", area: ", smeasure(out))

triangle = Triangle((0, 0), (1, 0), (0, 1))
clipper = Quadrangle((0.2, 0.2), (0.8, 0.2), (0.8, 0.8), (0.2, 0.8))
scratch = PolygonBuffer(cell)
intersect!(out, triangle, clipper; scratch=scratch)
println("triangle ∩ square: ", smeasure(out))
```

`vertices(out)` returns a view of the filled part of a buffer; it is
overwritten by the next operation on that buffer.

## Moments

`moments(cell)` and `moments(region, cell)` return the pair
`(area, first_moment)`, where `first_moment` is ``\int x \, dA`` in global
coordinates (a vector with units of length cubed). The centroid is
`first_moment / area`.

```@example clipping
area, first_moment = moments(plane, cell)
println("area:         ", area)
println("first moment: ", Tuple(first_moment))
println("centroid:     ", Tuple(first_moment / area))
```

`second_moments(cell, origin)` returns the signed area, the first moment
``\int (x - \text{origin}) \, dA`` and the second moment
``\int (x - \text{origin})(x - \text{origin})^T \, dA`` relative to `origin`, with
units of length squared, cubed and to the fourth power.

## Shift for a given area

`shift(cell, normal, area)` solves the inverse problem: it returns the shift
``s`` for which the cell clipped to ``n \cdot x \le s`` has the given area.
`PlanarHS(angle, area, cell)` combines this with the normal
``(\cos\theta, \sin\theta)``.

```@example clipping
n = SVector(cos(0.61), sin(0.61))
s = shift(cell, n, 0.25u"m^2")
println("shift: ", s, ", area check: ", smeasure(PlanarHS(n, s), cell))
plane_from_angle = PlanarHS(0.61, 0.25u"m^2", cell)
println("normal: ", Tuple(normal(plane_from_angle)), ", shift: ", plane_from_angle.shift)
```

## Level-set areas

`smeasure(Φ, cell)` returns the area of ``\{x \in \text{cell} : \Phi(x, y) \le 0\}``
for a real-valued function `Φ(x, y)` of the two coordinates (with units), or of
``\{x : \Phi(x, y)\}`` for a Boolean predicate. Divided by the cell area this is
the initial volume fraction of a VOF method.

The algorithm subdivides every edge of the cell into `nref` parts (default 8)
and locates sign changes of `Φ` between the subdivision points. Between two
crossings the interface is integrated as a height function over the chord with
a 16-point Gauss–Legendre rule. Cells where this is not accurate are split into
triangles recursively, at most `maxdepth` times (default 4). A feature that does
not change the sign of `Φ` at any of the edge subdivision points, such as a
drop strictly inside one cell, is not detected.

```@example levelset
using GeometricVOF, Meshes, Unitful

cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))

# A quarter disc centred at a corner: the boundary crosses two edges.
Ψ(x, y) = x^2 + y^2 - (0.6u"m")^2
println("quarter disc:          ", smeasure(Ψ, cell), ", π R²/4 = ", π * (0.6u"m")^2 / 4)
inside(x, y) = x^2 + y^2 ≤ (0.6u"m")^2
println("as Boolean predicate:  ", smeasure(inside, cell))

# A disc strictly inside the cell does not cross its edges and is missed ...
Φ(x, y) = (x - 0.5u"m")^2 + (y - 0.5u"m")^2 - (0.3u"m")^2
println("disc inside one cell:  ", smeasure(Φ, cell))
# ... but it is found on a grid whose cell edges it crosses.
grid = CartesianGrid((4, 4), (0.0, 0.0), (0.25, 0.25))
println("disc on a 4 × 4 grid:  ", sum(smeasure(Φ, c) for c in grid),
        ", π R² = ", π * (0.3u"m")^2)
```

Use a grid that resolves the features of `Φ`, or increase `nref` when a
feature crosses an edge between two subdivision points.

## Symmetric difference

`symmetric_difference(Φ, plane, cell)` is the area of the region inside the cell
where exactly one of the level set `Φ` and the half-space `plane` is liquid; it
measures the geometric error of a planar reconstruction. With two half-spaces,
`symmetric_difference(plane1, plane2, cell)` compares two planes.

```@example levelset
using StaticArrays
plane = PlanarHS(SVector(1.0, 1.0) / √2, 0.6u"m" / √2)   # x + y ≤ 0.6 m
println("level set vs plane:  ", symmetric_difference(Ψ, plane, cell))
println("two parallel planes: ",
        symmetric_difference(PlanarHS(SVector(0.0, 1.0), 0.5u"m"),
                             PlanarHS(SVector(0.0, 1.0), 0.4u"m"), cell))
```

## Donating regions

In a geometric (unsplit) VOF advection step, the liquid that crosses a face
during one time step is the liquid inside the face's *donating region*: the
polygon swept by the face when it is moved back along the velocity.
`donating_region(face, velocities, dt)` returns this polygon for a
`Segment` face with one velocity per face vertex. Its vertices are the two face
vertices followed by their upstream positions ``x_i - \Delta t\, u_i``.

The keyword `area` prescribes the signed area of the region, typically the flux
``\Delta t \int_f u \cdot n \, dS`` that makes the scheme conservative. The
midpoint of the upstream edge is then moved along that edge's normal to obtain
the prescribed area, which adds a fifth vertex.

```@example donating
using GeometricVOF, Meshes, StaticArrays, Unitful

face = Segment((0.0, 0.0), (0.0, 1.0))
velocities = (u"m/s" * [1.0, 0.2], u"m/s" * [0.6, -0.1])
dt = 0.4u"s"
plain = donating_region(face, velocities, dt)
corrected = donating_region(face, velocities, dt; area=0.32u"m^2")
println("without correction: ", smeasure(plain), ", ", nvertices(plain), " vertices")
println("with correction:    ", smeasure(corrected), ", ", nvertices(corrected), " vertices")

# The liquid part of the donating region.
out = PolygonBuffer(eltype(face.vertices))
donating_region!(out, face, velocities, dt; area=0.32u"m^2")
liquid = PolygonBuffer(eltype(face.vertices))
intersect!(liquid, out, PlanarHS(SVector(cos(1.2), sin(1.2)), 0.55u"m"))
println("liquid flux:        ", smeasure(liquid))
```

With the area correction the upstream edge has a vertex in its middle, so the
region has five vertices and need not be convex. The example
`examples/donating_region.jl` plots the regions of this example.
