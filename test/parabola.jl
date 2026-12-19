@testset "parabolic clipping and reconstruction" begin
    cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    origin = Point(0u"m", 0u"m")

    # y ≤ 0.4 + 0.2x²: area and first moments have elementary exact values.
    curve = Parabola([0.0, 1.0], .4u"m", -.4u"m^-1", origin)
    clipped = ParabolicPolygonBuffer(cell)
    @test intersect!(clipped, cell, curve) === clipped
    @test any(clipped.parabolic_faces[1:clipped.nr_verts])
    area, first_moment = moments(clipped)
    @test isapprox(area, (0.4 + 0.2 / 3)u"m^2"; rtol=100eps())
    @test isapprox(first_moment, [0.25, 0.11066666666666667]u"m^3"; rtol=100eps())
    @test moments(curve, cell) == moments(clipped)

    # Curves whose normal, shift, or curvature types require conversion still
    # clip into a buffer typed by the cell's point type.
    mixed_curve = Parabola([0, 1], 40u"cm", -0.004u"cm^-1", origin)
    mixed_out = ParabolicPolygonBuffer(cell)
    @test intersect!(mixed_out, cell, mixed_curve) === mixed_out
    @test isapprox(smeasure(mixed_out), area; rtol=100eps())

    # Positive curvature follows the complement path and still gets exact moments.
    complement_curve = Parabola([0.0, 1.0], .6u"m", .4u"m^-1", origin)
    complement_area, complement_moment = moments(complement_curve, cell)
    @test isapprox(complement_area, (0.6 - 0.2 / 3)u"m^2"; rtol=100eps())
    @test isapprox(complement_moment, [0.25, 0.144]u"m^3"; rtol=100eps())

    # Analytic constrained-volume derivatives agree with centered finite
    # differences for both planar and parabolic first moments.
    derivative_angle = .42
    derivative_volume = .37smeasure(cell)
    derivative_plane = PlanarHS(derivative_angle, derivative_volume, cell)
    plane_workspace = PolygonBuffer(cell)
    intersect!(plane_workspace, cell, derivative_plane)
    plane_derivative = GeometricVOF._planar_first_moment_angle_derivative(
        plane_workspace, derivative_plane)
    δθ = 1e-6
    plane_fd = (moments(PlanarHS(derivative_angle + δθ, derivative_volume, cell), cell)[2] -
        moments(PlanarHS(derivative_angle - δθ, derivative_volume, cell), cell)[2]) / (2δθ)
    @test isapprox(plane_derivative, plane_fd; rtol=2e-6)

    parabolic_workspace = ParabolicPolygonBuffer(cell)
    derivative_curve = GeometricVOF._parabola_with_area(derivative_angle,
        curve.curvature, derivative_volume, cell, origin; workspace=parabolic_workspace)
    intersect!(parabolic_workspace, cell, derivative_curve)
    dshift_angle, _ = GeometricVOF._parabolic_shift_derivatives(parabolic_workspace)
    parabolic_derivative = GeometricVOF._parabolic_first_moment_angle_derivative(
        parabolic_workspace, dshift_angle)
    curve_plus = GeometricVOF._parabola_with_area(derivative_angle + δθ,
        curve.curvature, derivative_volume, cell, origin; workspace=parabolic_workspace)
    curve_minus = GeometricVOF._parabola_with_area(derivative_angle - δθ,
        curve.curvature, derivative_volume, cell, origin; workspace=parabolic_workspace)
    parabolic_fd = (moments(curve_plus, cell)[2] - moments(curve_minus, cell)[2]) / (2δθ)
    @test isapprox(parabolic_derivative, parabolic_fd; rtol=2e-5)

    # MOF is exact for a planar interface when supplied its first moment.
    planar_truth = PlanarHS(GeometricVOF.angle_to_normal(.7), .55u"m")
    planar_fraction = smeasure(planar_truth, cell) / smeasure(cell)
    planar_moment = moments(planar_truth, cell)[2]
    planar = mof(PlanarHS(GeometricVOF.angle_to_normal(1.8), 0u"m"),
        planar_fraction, planar_moment, cell)
    @test isapprox(planar.𝛈, planar_truth.𝛈; atol=1e-5)
    @test isapprox(moments(planar, cell)[2], planar_moment; rtol=2e-5)

    # PMOF is exact when curvature is supplied.  PLVIRA recovers the same
    # interface from a 3×3 volume-fraction stencil.
    curved_fraction = area / smeasure(cell)
    pmof_curve = pmof(PlanarHS([1.0, 0.0], 0u"m"), curved_fraction,
        first_moment, curve.curvature, cell; origin=origin)
    @test isapprox(pmof_curve.𝛈, curve.𝛈; atol=1e-4)
    @test isapprox(moments(pmof_curve, cell)[2], first_moment; rtol=2e-5)

    mesh = CartesianGrid((3, 3), (-.5, -.5), (1 / 3, 1 / 3))
    central = mesh[5]
    stencil_curve = Parabola([0.0, 1.0], .1u"m", -.5u"m^-1", origin)
    fractions = [smeasure(stencil_curve, c) / smeasure(c) for c in mesh]
    stencil_areas = smeasure.(view(mesh, 1:9))

    # PLVIRA and PROST share this analytic angle/curvature gradient.
    gradient_angle = .73
    gradient_curvature = -.31u"m^-1"
    gradient_volume = fractions[5] * smeasure(central)
    gradient_curve = GeometricVOF._parabola_with_area(gradient_angle,
        gradient_curvature, gradient_volume, central, origin)
    gradient_workspace = ParabolicPolygonBuffer(central)
    _, analytic_angle, analytic_curvature = GeometricVOF._parabolic_lvira_costfun(
        gradient_curve, fractions, view(mesh, 1:9), stencil_areas, central,
        gradient_workspace)
    angle_plus = GeometricVOF._parabola_with_area(gradient_angle + δθ,
        gradient_curvature, gradient_volume, central, origin; workspace=gradient_workspace)
    angle_minus = GeometricVOF._parabola_with_area(gradient_angle - δθ,
        gradient_curvature, gradient_volume, central, origin; workspace=gradient_workspace)
    finite_angle = (GeometricVOF._parabolic_lvira_costfun(angle_plus, fractions,
        view(mesh, 1:9), stencil_areas, central, gradient_workspace)[1] -
        GeometricVOF._parabolic_lvira_costfun(angle_minus, fractions,
            view(mesh, 1:9), stencil_areas, central, gradient_workspace)[1]) / (2δθ)
    δκ = 1e-6u"m^-1"
    curvature_plus = GeometricVOF._parabola_with_area(gradient_angle,
        gradient_curvature + δκ, gradient_volume, central, origin; workspace=gradient_workspace)
    curvature_minus = GeometricVOF._parabola_with_area(gradient_angle,
        gradient_curvature - δκ, gradient_volume, central, origin; workspace=gradient_workspace)
    finite_curvature = (GeometricVOF._parabolic_lvira_costfun(curvature_plus, fractions,
        view(mesh, 1:9), stencil_areas, central, gradient_workspace)[1] -
        GeometricVOF._parabolic_lvira_costfun(curvature_minus, fractions,
            view(mesh, 1:9), stencil_areas, central, gradient_workspace)[1]) / (2δκ)
    @test isapprox(analytic_angle, finite_angle; rtol=2e-6)
    @test isapprox(analytic_curvature, finite_curvature; rtol=2e-6)

    plvira_curve = plvira(PlanarHS([1.0, 0.0], 0u"m"), fractions[5],
        stencil_curve.curvature, central, fractions, view(mesh, 1:9);
        cmeasures=stencil_areas, origin=origin)
    @test isapprox(plvira_curve.𝛈, stencil_curve.𝛈; atol=5e-4)
    @test isapprox(smeasure(plvira_curve, central) / smeasure(central), fractions[5]; rtol=100eps())

    prost_curve = prost(PlanarHS([1.0, 0.0], 0u"m"), fractions[5], central,
        fractions, view(mesh, 1:9); cmeasures=stencil_areas, origin=origin,
        curvature_bounds=(-1u"m^-1", 1u"m^-1"), maxiters=50)
    @test prost_curve isa Parabola
    @test isapprox(smeasure(prost_curve, central) / smeasure(central), fractions[5]; rtol=100eps())
end
function _parabola_bf_square(θ, κ, s, N, x0=-0.5, y0=-0.5)
    n1, n2 = cos(θ), sin(θ)
    t1, t2 = -n2, n1
    count = 0
    @inbounds for j in 1:N
        y = y0 + (j - 0.5) / N
        for i in 1:N
            x = x0 + (i - 0.5) / N
            τ = t1 * x + t2 * y
            if n1 * x + n2 * y - s + κ * τ^2 / 2 ≤ 0
                count += 1
            end
        end
    end
    return count / (N * N)
end

function _parabola_bf_hexagon(θ, κ, s, vertices, N)
    n1, n2 = cos(θ), sin(θ)
    t1, t2 = -n2, n1
    count = 0
    @inbounds for j in 1:N
        y = (j - 0.5) / N
        for i in 1:N
            x = (i - 0.5) / N
            inside_poly = true
            for k in eachindex(vertices)
                x1, y1 = vertices[k]
                x2, y2 = vertices[mod1(k + 1, length(vertices))]
                if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) < 0
                    inside_poly = false
                    break
                end
            end
            inside_poly || continue
            xo, yo = x - 0.5, y - 0.5
            τ = t1 * xo + t2 * yo
            if n1 * xo + n2 * yo - s + κ * τ^2 / 2 ≤ 0
                count += 1
            end
        end
    end
    return count / (N * N)
end

function _parabola_bf_polygon(θ, κ, s, vertices, N)
    n1, n2 = cos(θ), sin(θ)
    t1, t2 = -n2, n1
    xmin = xmax = vertices[1][1]
    ymin = ymax = vertices[1][2]
    for vertex in vertices
        xmin = min(xmin, vertex[1])
        xmax = max(xmax, vertex[1])
        ymin = min(ymin, vertex[2])
        ymax = max(ymax, vertex[2])
    end
    h = max(xmax - xmin, ymax - ymin) / N
    nx = max(1, ceil(Int, (xmax - xmin) / h))
    ny = max(1, ceil(Int, (ymax - ymin) / h))
    dx = (xmax - xmin) / nx
    dy = (ymax - ymin) / ny
    nv = length(vertices)
    count = 0
    @inbounds for j in 1:ny
        y = ymin + (j - 0.5) * dy
        for i in 1:nx
            x = xmin + (i - 0.5) * dx
            inside_poly = true
            for k in 1:nv
                x1, y1 = vertices[k]
                x2, y2 = vertices[mod1(k + 1, nv)]
                if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) < 0
                    inside_poly = false
                    break
                end
            end
            inside_poly || continue
            τ = t1 * x + t2 * y
            if n1 * x + n2 * y - s + κ * τ^2 / 2 ≤ 0
                count += 1
            end
        end
    end
    return count / (nx * ny) * (xmax - xmin) * (ymax - ymin)
end

@testset "parabolic clipping matches brute force" begin
    cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    origin = Point(0.5, 0.5)
    N = 300

    # Verified example from the numerical audit (F1): the old shortcut returned
    # the whole cell (1.0 m²) instead of about 0.994 m².
    verified = Parabola(SVector(cos(1.197), sin(1.197)), 0.5325u"m", -2.89u"m^-1",
        origin)
    verified_area = ustrip(smeasure(verified, cell))
    verified_bf = _parabola_bf_square(1.197, -2.89, 0.5325, 400)
    @test abs(verified_area - verified_bf) ≤ 2e-3
    @test abs(verified_area - 1.0) > 2e-3

    rng = Random.Xoshiro(1)
    for _ in 1:400
        θ = 2π * rand(rng)
        κ = 8 * (2rand(rng) - 1)
        s = 0.8 * (2rand(rng) - 1)
        p = Parabola(SVector(cos(θ), sin(θ)), s * u"m", κ * u"m^-1", origin)
        reference = _parabola_bf_square(θ, κ, s, N)
        @test abs(ustrip(smeasure(p, cell)) - reference) ≤ 2e-3
    end

    hex_vertices = [(0.5 + 0.5 * cos(2π * k / 6), 0.5 + 0.5 * sin(2π * k / 6))
        for k in 0:5]
    hexagon = Ngon(hex_vertices...)
    rng_hex = Random.Xoshiro(2)
    for _ in 1:100
        θ = 2π * rand(rng_hex)
        κ = 8 * (2rand(rng_hex) - 1)
        s = 0.8 * (2rand(rng_hex) - 1)
        p = Parabola(SVector(cos(θ), sin(θ)), s * u"m", κ * u"m^-1", origin)
        reference = _parabola_bf_hexagon(θ, κ, s, hex_vertices, N)
        @test abs(ustrip(smeasure(p, hexagon)) - reference) ≤ 2e-3
    end
end

@testset "parabolic clipping with vertices on the curve" begin
    cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))

    # Audit reproducers: roots at the vertex (1, 1) used to lose an arc.
    for (θ, κ) in ((6.2125, -13.49), (2.3585, 13.0))
        p = Parabola(SVector(cos(θ), sin(θ)), 0.0u"m", κ * u"m^-1",
            Point(1.0, 1.0))
        reference = _parabola_bf_square(θ, κ, 0.0, 400, -1.0, -1.0)
        @test abs(ustrip(smeasure(p, cell)) - reference) ≤ 2e-3
    end

    hex_vertices = [(0.5 + 0.5 * cos(2π * k / 6), 0.5 + 0.5 * sin(2π * k / 6))
        for k in 0:5]
    shapes = (
        (cell, [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]),
        (Triangle((0, 0), (1, 0), (0, 1)),
            [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)]),
        (Ngon(hex_vertices...), hex_vertices),
        (Quadrangle((0, 0), (1, 0), (1, 0.1), (0, 0.1)),
            [(0.0, 0.0), (1.0, 0.0), (1.0, 0.1), (0.0, 0.1)]),
    )
    rng = Random.Xoshiro(4)
    N = 700
    for (shape, vertices) in shapes
        cell_area = ustrip(smeasure(shape))
        for _ in 1:250
            ox, oy = vertices[rand(rng, 1:length(vertices))]
            relative = [(x - ox, y - oy) for (x, y) in vertices]
            θ = 2π * rand(rng)
            κ = 20 * (2rand(rng) - 1)
            p = Parabola(SVector(cos(θ), sin(θ)), 0.0u"m", κ * u"m^-1",
                Point(ox, oy))
            fraction = _parabola_bf_polygon(θ, κ, 0.0, relative, N) / cell_area
            @test abs(ustrip(smeasure(p, shape)) - fraction * cell_area) ≤
                3e-3 * cell_area
        end
    end
end

@testset "parabolic clipping of triangles grows storage on demand" begin
    triangle = Triangle((0, 0), (1, 0), (0, 1))
    cell_area = ustrip(smeasure(triangle))

    # Audit reproducer needs 9 vertices, above the default storage of 8.
    θ, κ, s = 0.2901, -18.5, -0.464
    origin = (0.460, 0.175)
    p = Parabola(SVector(cos(θ), sin(θ)), s * u"m", κ * u"m^-1",
        Point(origin...))
    relative = [(x - origin[1], y - origin[2])
        for (x, y) in ((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))]
    reference = _parabola_bf_polygon(θ, κ, s, relative, 700)
    @test abs(ustrip(smeasure(p, triangle)) - reference) ≤ 2e-3 * cell_area

    rng = Random.Xoshiro(1)
    max_vertices = 0
    for _ in 1:2000
        θ = 2π * rand(rng)
        κ = 20 * (2rand(rng) - 1)
        s = 1.5 * (2rand(rng) - 1)
        ox, oy = rand(rng), rand(rng)
        p = Parabola(SVector(cos(θ), sin(θ)), s * u"m", κ * u"m^-1",
            Point(ox, oy))
        out = intersect(triangle, p)
        @test smeasure(out) isa Quantity
        max_vertices = max(max_vertices, out.nr_verts)
    end
    @test max_vertices ≥ 9
end

@testset "empty PolygonBuffer moments type" begin
    metre_cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    cm_cell = Quadrangle((0u"cm", 0u"cm"), (100u"cm", 0u"cm"),
        (100u"cm", 100u"cm"), (0u"cm", 100u"cm"))
    for (cell, area_unit) in ((metre_cell, u"m^2"), (cm_cell, u"cm^2"))
        empty = PolygonBuffer(cell)
        filled = PolygonBuffer(cell)
        copy!(filled, cell)
        empty_moments = @inferred moments(empty)
        filled_moments = @inferred moments(filled)
        @test typeof(empty_moments) == typeof(filled_moments)
        @test empty_moments[1] == zero(filled_moments[1])
        @test empty_moments[2] == zero(filled_moments[2])
        @test unit(empty_moments[1]) == area_unit
    end
end

@testset "parabolic area constraint" begin
    cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    origin = Point(0.5, 0.5)
    area = smeasure(cell)
    rng = Random.Xoshiro(3)
    for _ in 1:300
        θ = 2π * rand(rng)
        κ = 8 * (2rand(rng) - 1) * u"m^-1"
        fraction = 0.02 + 0.96 * rand(rng)
        p = GeometricVOF._parabola_with_area(θ, κ, fraction * area, cell, origin)
        @test isapprox(smeasure(p, cell), fraction * area; atol=1e-10u"m^2")
    end
end

@testset "offset invariance of moments" begin
    h = 1e-2
    offsets = (0.0, 1.0, 1e2, 1e4)

    # Same straight-sided cell at increasing offsets.  The reference area uses
    # the stored side length (X + h) - X, avoiding input rounding in X + h.
    for X in offsets
        cellX = Quadrangle((X, X), (X + h, X), (X + h, X + h), (X, X + h))
        area, moment = moments(cellX)
        dx = (X + h) - X
        @test abs(ustrip(area) - dx^2) ≤ 1e-13 * dx^2
        centroid = ustrip.(moment ./ area)
        @test abs(centroid[1] - (X + h / 2)) ≤ 1e-12 * max(1, X)
        @test abs(centroid[2] - (X + h / 2)) ≤ 1e-12 * max(1, X)
    end

    # Parabola-clipped cell translated rigidly with its origin.  Build the
    # unshifted reference from the exact stored relative coordinates, so only
    # the moments computation, not input rounding of X + h, is tested.
    base_cell = Quadrangle((0, 0), (h, 0), (h, h), (0, h))
    base_origin = Point(h / 2, h / 2)
    θ0 = 0.4
    κ0 = 20.0u"m^-1"
    s0 = 2e-3u"m"
    base_curve = Parabola(SVector(cos(θ0), sin(θ0)), s0, κ0, base_origin)
    base_area, base_moment = moments(base_curve, base_cell)
    base_centroid = ustrip.(base_moment ./ base_area)
    for X in offsets
        cellX = Quadrangle((X, X), (X + h, X), (X + h, X + h), (X, X + h))
        originX = Point(X + h / 2, X + h / 2)
        curveX = Parabola(SVector(cos(θ0), sin(θ0)), s0, κ0, originX)
        areaX, momentX = moments(curveX, cellX)
        dx = (X + h) - X
        ox = ustrip(originX.coords.x) - X
        local_cell = Quadrangle((0, 0), (dx, 0), (dx, dx), (0, dx))
        local_origin = Point(ox, ox)
        local_curve = Parabola(SVector(cos(θ0), sin(θ0)), s0, κ0, local_origin)
        ref_area, _ = moments(local_curve, local_cell)
        @test abs(ustrip(areaX) - ustrip(ref_area)) ≤ 1e-13 * ustrip(ref_area)
        centroidX = ustrip.(momentX ./ areaX)
        @test abs(centroidX[1] - (X + base_centroid[1])) ≤ 1e-12 * max(1, X)
        @test abs(centroidX[2] - (X + base_centroid[2])) ≤ 1e-12 * max(1, X)
    end
end

@testset "parabolic shift clamps roundoff area excess" begin
    cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    origin = Point(0.5, 0.5)
    η = SVector(cos(0.3), sin(0.3))
    κ = -2.0u"m^-1"
    total_area = smeasure(cell)

    high = GeometricVOF._parabolic_shift(cell, η, κ, origin,
        total_area * (1 + 2eps()))
    @test high isa Quantity
    @test isfinite(ustrip(high))
    low = GeometricVOF._parabolic_shift(cell, η, κ, origin,
        -eps() * total_area)
    @test low isa Quantity
    @test isfinite(ustrip(low))
    @test_throws DomainError GeometricVOF._parabolic_shift(cell, η, κ, origin,
        1.01 * total_area)
end
