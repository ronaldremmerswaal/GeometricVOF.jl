# Reproducible microbenchmarks for the public 2D VOF operations. Run from the
# repository root with `julia --project=benchmark benchmark/benchmarks.jl`. The fixtures
# deliberately use a non-axis-aligned interface and reusable workspaces. This
# makes regressions in the clipping/reconstruction hot path visible while keeping
# setup out of the measurements.
using BenchmarkTools
using GeometricVOF
using Meshes
using StaticArrays
using Unitful

function reconstruction_fixture()
    mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
    central_index = 5
    normal = SVector(cos(0.73), sin(0.73))
    reference = PlanarHS(normal, 0.12u"m")
    fractions = [smeasure(reference, cell) / smeasure(cell) for cell in mesh]
    central = mesh[central_index]
    initial = PlanarHS(SVector(cos(1.2), sin(1.2)), 0u"m")
    cells = view(mesh, 1:9)
    cell_areas = smeasure.(cells)
    workspace = StaticNgon(central)
    shifts = MVector{32, Float64}(undef)

    return (; mesh, central, cells, fractions, initial, cell_areas, workspace, shifts)
end

const QUAD = Quadrangle((-0.1, -0.1), (0.9, -0.1), (0.9, 0.9), (-0.1, 0.9))
const HALFSPACE = PlanarHS(SVector(cos(0.61), sin(0.61)), 0.42u"m")
const CLIP_OUTPUT = StaticNgon(QUAD)
const CLIP_WORKSPACE = StaticNgon(QUAD)
const SHIFT_WORKSPACE = StaticNgon(QUAD)
const SHIFT_SCRATCH = MVector{32, Float64}(undef)
const SHIFT_NORMAL = SVector(cos(0.61), sin(0.61))
const SHIFT_AREA = 0.37u"m^2"
const CURVED_LEVELSET = (x, y) -> y - (0.35u"m" + 0.15 * (x / u"m")^2 * u"m")
const RECONSTRUCTION = reconstruction_fixture()
const PARABOLA_ORIGIN = Point(0u"m", 0u"m")
const PARABOLA = Parabola(SVector(0.0, 1.0), 0.4u"m", -0.4u"m^-1", PARABOLA_ORIGIN)
const PARABOLA_OUTPUT = StaticParabolicNgon(QUAD, PARABOLA)
const PARABOLA_AREA = smeasure(PARABOLA, QUAD)
const PARABOLA_MOMENT = moments(PARABOLA, QUAD)[2]
const MOF_INITIAL = PlanarHS(SVector(cos(1.2), sin(1.2)), 0u"m")
const MOF_REFERENCE = PlanarHS(SVector(cos(0.73), sin(0.73)), 0.12u"m")
const MOF_FRACTION = smeasure(MOF_REFERENCE, QUAD) / smeasure(QUAD)
const MOF_MOMENT = moments(MOF_REFERENCE, QUAD)[2]
const PMOF_INITIAL = PlanarHS(SVector(1.0, 0.0), 0u"m")
const PMOF_FRACTION = PARABOLA_AREA / smeasure(QUAD)
const STENCIL_PARABOLA = Parabola(SVector(0.0, 1.0), 0.1u"m", -0.5u"m^-1", PARABOLA_ORIGIN)
const STENCIL_FRACTIONS = [smeasure(STENCIL_PARABOLA, cell) / smeasure(cell)
    for cell in RECONSTRUCTION.cells]
const STENCIL_WORKSPACE = StaticParabolicNgon(RECONSTRUCTION.central, STENCIL_PARABOLA)
const TRIANGLE = Triangle((0., 0.), (1., 0.), (0., 1.))

function lvira_sweep_fixture(; N=64)
    R = 0.25u"m"
    Φ(x, y) = (x - .5u"m")^2 + (y - .5u"m")^2 - R^2 * (1 + .1cos(.1 + 5atan(y - .5u"m", x - .5u"m")))^2

    hx = 1.333333u"m" / N
    hy = 0.966666u"m" / N
    mesh = CartesianGrid((N, N), (0., 0.), (hx, hy))

    inds = LinearIndices(size(mesh))
    αs = reshape([smeasure(Φ, c) / smeasure(c) for c ∈ mesh], (N, N))

    return (; mesh, inds, αs)
end

function lvira_sweep(mesh, inds, αs; α_tol=1E-8)
    recons = PlanarHS[]
    workspace = StaticNgon(mesh[1])
    shift_workspace = MVector{30, Float64}(undef)
    for i = 2 : size(inds, 1)-1, j = 2 : size(inds, 2)-1
        if αs[i, j] < α_tol || αs[i, j] > 1 - α_tol
            continue
        end
        c = mesh[i, j]
        xc = centroid(c)
        θ0 = atan(xc.coords.y, xc.coords.x) + .1
        p0 = PlanarHS(SVector(cos(θ0), sin(θ0)), 0u"m")

        p_recon = lvira(p0, αs[i, j], c, view(αs, i-1:i+1, j-1:j+1),
            view(mesh, inds[i-1:i+1, j-1:j+1][:]);
            workspace=workspace, shift_workspace=shift_workspace)
        push!(recons, p_recon)
    end

    recons
end

const LVIRA_SWEEP = lvira_sweep_fixture()

const SUITE = BenchmarkGroup()
SUITE["clip"]["convenience"] = @benchmarkable intersect($QUAD, $HALFSPACE)
SUITE["clip"]["workspace"] = @benchmarkable intersect!($CLIP_OUTPUT, $QUAD, $HALFSPACE)
SUITE["clip"]["parabola_workspace"] = @benchmarkable intersect!($PARABOLA_OUTPUT, $QUAD, $PARABOLA)
SUITE["clip"]["polygon_convenience"] = @benchmarkable intersect($QUAD, $TRIANGLE)
SUITE["clip"]["polygon_workspace"] = @benchmarkable intersect!(
    $CLIP_OUTPUT, $QUAD, $TRIANGLE; workspace=$CLIP_WORKSPACE,
)
SUITE["area"]["halfspace"] = @benchmarkable smeasure($HALFSPACE, $QUAD)
SUITE["area"]["levelset"] = @benchmarkable smeasure($CURVED_LEVELSET, $QUAD)
SUITE["area"]["parabola"] = @benchmarkable smeasure($PARABOLA, $QUAD; workspace=$PARABOLA_OUTPUT)
SUITE["moments"]["parabola"] = @benchmarkable moments($PARABOLA, $QUAD; workspace=$PARABOLA_OUTPUT)
SUITE["shift"]["workspace"] = @benchmarkable shift(
    $QUAD, $SHIFT_NORMAL, $SHIFT_AREA;
    workspace=$SHIFT_WORKSPACE, shift_workspace=$SHIFT_SCRATCH,
)
SUITE["reconstruction"]["lvira"] = @benchmarkable lvira(
    $RECONSTRUCTION.initial,
    $RECONSTRUCTION.fractions[5],
    $RECONSTRUCTION.central,
    $RECONSTRUCTION.fractions,
    $RECONSTRUCTION.cells;
    workspace=$RECONSTRUCTION.workspace,
    shift_workspace=$RECONSTRUCTION.shifts,
)
SUITE["reconstruction"]["mof"] = @benchmarkable mof(
    $MOF_INITIAL, $MOF_FRACTION, $MOF_MOMENT, $QUAD;
    workspace=$CLIP_WORKSPACE, shift_workspace=$SHIFT_SCRATCH,
)
SUITE["reconstruction"]["pmof"] = @benchmarkable pmof(
    $PMOF_INITIAL, $PMOF_FRACTION, $PARABOLA_MOMENT, $PARABOLA.curvature, $QUAD;
    origin=$PARABOLA_ORIGIN, workspace=$PARABOLA_OUTPUT,
) samples=1_000 evals=1
SUITE["reconstruction"]["plvira"] = @benchmarkable plvira(
    $PMOF_INITIAL, $STENCIL_FRACTIONS[5], $STENCIL_PARABOLA.curvature,
    $RECONSTRUCTION.central, $STENCIL_FRACTIONS, $RECONSTRUCTION.cells;
    cmeasures=$RECONSTRUCTION.cell_areas, origin=$PARABOLA_ORIGIN,
    workspace=$STENCIL_WORKSPACE,
) samples=1_000 evals=1
SUITE["reconstruction"]["prost"] = @benchmarkable prost(
    $PMOF_INITIAL, $STENCIL_FRACTIONS[5], $RECONSTRUCTION.central,
    $STENCIL_FRACTIONS, $RECONSTRUCTION.cells;
    cmeasures=$RECONSTRUCTION.cell_areas, origin=$PARABOLA_ORIGIN,
    curvature_bounds=(-1u"m^-1", 1u"m^-1"), maxiters=100,
    workspace=$STENCIL_WORKSPACE,
) samples=1_000 evals=1
SUITE["reconstruction"]["lvira_sweep_64x64"] = @benchmarkable lvira_sweep(
    $LVIRA_SWEEP.mesh, $LVIRA_SWEEP.inds, $LVIRA_SWEEP.αs,
) samples=200 evals=1

if abspath(PROGRAM_FILE) == @__FILE__
    println("GeometricVOF 2D benchmark suite")
    println("Julia ", VERSION, " on ", Sys.MACHINE)
    results = run(SUITE; verbose=true)
    println("\nSummary (minimum time, allocation estimate)")
    for (group_name, group) in results
        for (name, trial) in group
            println(rpad("$(group_name)/$(name)", 36),
                rpad(BenchmarkTools.prettytime(minimum(trial).time), 14),
                rpad(string(minimum(trial).memory), 10), "bytes")
        end
    end
end
