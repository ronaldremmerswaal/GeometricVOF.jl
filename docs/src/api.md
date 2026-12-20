# API reference

```@meta
CurrentModule = GeometricVOF
```

```@docs
GeometricVOF
```

## Regions and buffers

```@docs
PlanarHS
Parabola
PolygonBuffer
ParabolicPolygonBuffer
Workspace
normal
complement
distance
```

## Clipping, areas and moments

```@docs
smeasure
moments
second_moments
shift
Base.intersect
Base.intersect!
nvertices
Meshes.vertices
Base.copy!
Base.empty!
Base.isempty
Base.sizehint!
```

## Level sets

`smeasure(Φ, cell)` (see [`smeasure`](@ref)) computes level-set areas.

```@docs
symmetric_difference
```

## Interface reconstruction

```@docs
lvira
mof
pmof
plvira
prost
```

## Donating regions

```@docs
donating_region
donating_region!
```
