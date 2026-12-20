# Performance

The operations of this package are called once or several times per cell and
time step, so their cost is dominated by small, repeated computations. The
package is written so that these calls do not allocate memory once their
scratch storage exists.

## The `Workspace` rule

Every function that needs scratch storage takes a keyword `workspace`. A
[`Workspace`](@ref) holds all of it: clipping buffers, the gathered
reconstruction stencil, and the storage of the level-set integration. Without
the keyword a new workspace is created for every call.

- Create one workspace before a loop and pass it to every call in the loop.
  After the first calls (the *warm-up*) the workspace has grown to the sizes
  the loop needs, and from then on the calls perform no heap allocations. The
  exception is [`prost`](@ref), which allocates inside Optim.jl.
- A workspace owns mutable buffers. Never share one between tasks that run at
  the same time; give every task its own workspace.

The workspace is created from a cell (or a point type); it can then be used for
cells of any number of vertices with the same coordinate type.

## Buffers grow on demand

[`PolygonBuffer`](@ref), [`ParabolicPolygonBuffer`](@ref) and every vector inside
a `Workspace` grow when an operation needs more room. The `capacity` keyword
only sets the initial size, and a too small initial capacity is not an error:

```@example growth
using GeometricVOF, Meshes, StaticArrays, Unitful

hexagon = Ngon([(cos(k * π / 3), sin(k * π / 3)) for k in 0:5]...)
buffer = PolygonBuffer(hexagon; capacity=2)
intersect!(buffer, hexagon, PlanarHS(SVector(1.0, 0.2), 0.3u"m"))
println("vertices: ", nvertices(buffer), ", area: ", smeasure(buffer))
```

## Checking allocations

Measure allocations with `@allocated` inside a function, after a first call
that compiles the code and warms the workspace. (At the top level of a script
`@allocated` also counts the allocations caused by untyped global variables.)

```@example allocations
using GeometricVOF, Meshes, StaticArrays, Unitful

function allocations(mesh, fractions, workspace)
    guess = PlanarHS(SVector(1.0, 0.0), 0u"m")
    stencil = view(mesh, 1:9)
    run() = lvira(guess, fractions[5], mesh[5], fractions, stencil; workspace)
    run()                           # compile and warm up
    return @allocated run()
end

mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
truth = PlanarHS(SVector(cos(0.73), sin(0.73)), 0.12u"m")
fractions = [smeasure(truth, c) / smeasure(c) for c in mesh]
println("bytes allocated by a warmed lvira call: ",
        allocations(mesh, fractions, Workspace(mesh[1])))
```

The same measurement for `prost`, which delegates the search to Optim.jl:

```@example allocations
using Optim

function prost_allocations(mesh, fractions, workspace)
    guess = PlanarHS(SVector(1.0, 0.0), 0u"m")
    stencil = view(mesh, 1:9)
    run() = prost(guess, fractions[5], mesh[5], fractions, stencil; workspace)
    run()                           # compile and warm up
    return @allocated run()
end

println("bytes allocated by a warmed prost call: ",
        prost_allocations(mesh, fractions, Workspace(mesh[1])))
```

The package's test suite (`test/allocations.jl`) checks that warmed calls
allocate nothing for clipping,
areas, moments, second moments, `shift`, level-set areas, the symmetric
difference, donating regions and all reconstructions except `prost`.

## Threads

Use one workspace per task. The example below computes the volume fractions of
a disc on a grid with one task per chunk of cells; each task creates its own
workspace and writes to its own part of the output.

```@example threads
using GeometricVOF, Meshes, Unitful

Φ(x, y) = x^2 + y^2 - (0.3u"m")^2
mesh = CartesianGrid((64, 64), (-0.5, -0.5), (1 / 64, 1 / 64))
fractions = zeros(length(mesh))

chunks = Iterators.partition(eachindex(fractions), cld(length(fractions), 4 * Threads.nthreads()))
tasks = map(chunks) do chunk
    Threads.@spawn begin
        workspace = Workspace(mesh[1])         # one workspace per task
        for i in chunk
            cell = mesh[i]
            fractions[i] = smeasure(Φ, cell; workspace) / smeasure(cell)
        end
    end
end
foreach(wait, tasks)
println("threads: ", Threads.nthreads(), ", tasks: ", length(tasks))
println("liquid area: ", sum(fractions) * (1 / 64)^2, " m², π R² = ", π * 0.3^2, " m²")
```

## The Optim.jl extension

[`prost`](@ref) is defined in GeometricVOF, but its method lives in a package
extension that is loaded when Optim.jl is loaded (`using Optim`). GeometricVOF
itself therefore does not depend on Optim.jl. Calling `prost` without the
extension throws an `ArgumentError` that asks you to load Optim.jl.

## Precompilation

GeometricVOF runs a precompilation workload (PrecompileTools.jl) when it is
installed. It covers clipping by half-spaces, parabolas and polygons, areas and
moments, second moments, `shift`, the symmetric difference, level-set areas,
`lvira`, `mof` and `donating_region!`, for `Triangle` and `Quadrangle` cells
with `Float64` coordinates in metres. Other cell or coordinate types, and the parabolic
reconstructions, are compiled on their first call.

The benchmark suite in `benchmark/` (see `benchmark/README.md` in the
repository) times these operations with and without a workspace.
