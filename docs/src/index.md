# GeometricVOF.jl

GeometricVOF.jl provides the geometric operations of a two-dimensional
volume-of-fluid (VOF) method on polygonal cells from
[Meshes.jl](https://github.com/JuliaGeometry/Meshes.jl). It clips convex
polygons by straight and parabolic interfaces, computes areas and first moments
of the clipped regions, initialises volume fractions from a level set,
reconstructs interfaces from volume fractions (LVIRA, MOF and their parabolic
counterparts PLVIRA, PMOF and PROST), and constructs the donating regions of
faces for geometric advection. Coordinates carry
[Unitful.jl](https://github.com/PainterQubits/Unitful.jl) units, and so do all
lengths, areas and moments that the package returns.

![Interface of a three-lobed shape on an 8 by 8 grid. Cells are shaded by their volume fraction. Left: straight segments reconstructed with LVIRA. Right: parabolic arcs reconstructed with PROST. The exact interface is drawn as a thin black line.](assets/hero.png)

The figure shows a smooth interface on an 8 × 8 grid, with cells shaded by
their liquid volume fraction. On the left the interface is reconstructed with
LVIRA (one straight segment per cell); on the right with PROST (one parabolic
arc per cell, curvature fitted). It is produced by `examples/hero.jl`.

## Installation

The package is not registered. Install it from GitHub:

```julia
using Pkg
Pkg.add(url="https://github.com/ronaldremmerswaal/GeometricVOF.jl")
```

The reconstruction method `prost` additionally needs
[Optim.jl](https://github.com/JuliaNLSolvers/Optim.jl) to be loaded
(`using Optim`); all other functions work without it.

## Quick start

```@example quickstart
using GeometricVOF, Meshes, StaticArrays, Unitful

cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))       # unit square, lengths in m
plane = PlanarHS(SVector(cos(0.6), sin(0.6)), 0.5u"m")  # liquid where normal ⋅ x ≤ 0.5 m
println("liquid area:    ", smeasure(plane, cell))
println("first moment:   ", Tuple(moments(plane, cell)[2]))

# The shift that gives a prescribed liquid area for the same normal.
s = shift(cell, normal(plane), 0.25u"m^2")
println("shift for 0.25 m²: ", s)

# Liquid areas of a disc of radius 0.3 m on a 4 × 4 grid covering the square.
Φ(x, y) = (x - 0.5u"m")^2 + (y - 0.5u"m")^2 - (0.3u"m")^2
grid = CartesianGrid((4, 4), (0.0, 0.0), (0.25, 0.25))
areas = [smeasure(Φ, c) for c in grid]
println("disc area:      ", sum(areas), " (π R² = ", π * (0.3u"m")^2, ")")
```

## Contents

```@contents
Pages = ["tutorial.md", "reconstruction.md", "performance.md", "api.md"]
Depth = 2
```

The repository also contains standalone scripts in `examples/`:
`reconstruction.jl` (LVIRA on a circle with a convergence check),
`parabolic.jl` (LVIRA, PLVIRA and PROST compared on a circle),
`donating_region.jl` (donating region of a face, with and without the area
correction) and `hero.jl` (the figure above). Run them with
`julia --project=examples examples/<name>.jl` after
`julia --project=examples -e 'using Pkg; Pkg.instantiate()'`.
