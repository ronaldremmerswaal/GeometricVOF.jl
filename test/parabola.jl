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

    parabolic_workspace = Workspace(cell)
    derivative_curve = GeometricVOF._parabola_with_area(derivative_angle,
        curve.curvature, derivative_volume, cell, origin; workspace=parabolic_workspace)
    derivative_buffer = parabolic_workspace.parabolic
    intersect!(derivative_buffer, cell, derivative_curve)
    dshift_angle, _ = GeometricVOF._parabolic_shift_derivatives(derivative_buffer)
    parabolic_derivative = GeometricVOF._parabolic_first_moment_angle_derivative(
        derivative_buffer, dshift_angle)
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
    gradient_workspace = Workspace(central)
    stencil_cells = view(mesh, 1:9)
    GeometricVOF._gather_stencil!(gradient_workspace, stencil_cells, stencil_areas)
    _, analytic_angle, analytic_curvature = GeometricVOF._parabolic_lvira_costfun(
        gradient_curve, fractions, central, gradient_workspace)
    angle_plus = GeometricVOF._parabola_with_area(gradient_angle + δθ,
        gradient_curvature, gradient_volume, central, origin; workspace=gradient_workspace)
    angle_minus = GeometricVOF._parabola_with_area(gradient_angle - δθ,
        gradient_curvature, gradient_volume, central, origin; workspace=gradient_workspace)
    finite_angle = (GeometricVOF._parabolic_lvira_costfun(angle_plus, fractions,
        central, gradient_workspace)[1] -
        GeometricVOF._parabolic_lvira_costfun(angle_minus, fractions,
            central, gradient_workspace)[1]) / (2δθ)
    δκ = 1e-6u"m^-1"
    curvature_plus = GeometricVOF._parabola_with_area(gradient_angle,
        gradient_curvature + δκ, gradient_volume, central, origin; workspace=gradient_workspace)
    curvature_minus = GeometricVOF._parabola_with_area(gradient_angle,
        gradient_curvature - δκ, gradient_volume, central, origin; workspace=gradient_workspace)
    finite_curvature = (GeometricVOF._parabolic_lvira_costfun(curvature_plus, fractions,
        central, gradient_workspace)[1] -
        GeometricVOF._parabolic_lvira_costfun(curvature_minus, fractions,
            central, gradient_workspace)[1]) / (2δκ)
    @test isapprox(analytic_angle, finite_angle; rtol=2e-6)
    @test isapprox(analytic_curvature, finite_curvature; rtol=2e-6)

    plvira_curve = plvira(PlanarHS([1.0, 0.0], 0u"m"), fractions[5],
        stencil_curve.curvature, central, fractions, view(mesh, 1:9);
        areas=stencil_areas, origin=origin)
    @test isapprox(plvira_curve.𝛈, stencil_curve.𝛈; atol=5e-4)
    @test isapprox(smeasure(plvira_curve, central) / smeasure(central), fractions[5]; rtol=100eps())

    prost_curve = @inferred prost(PlanarHS([1.0, 0.0], 0u"m"), fractions[5],
        central, fractions, view(mesh, 1:9); areas=stencil_areas, origin=origin,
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


function _reference_parabolic_shift(c, 𝛈::SVector{2}, curvature, origin,
    target_area; workspace=Workspace(c), iterations::Integer=56)
    total_area = smeasure(c)
    lo = zero(total_area)
    tolerance = 8 * eps(ustrip(total_area)) * unit(total_area)
    if target_area < lo
        lo - target_area ≤ tolerance || throw(DomainError(target_area))
        target_area = lo
    elseif target_area > total_area
        target_area - total_area ≤ tolerance || throw(DomainError(target_area))
        target_area = total_area
    end
    verts = GeometricVOF._vertices(c)
    τmax = zero(first(verts).coords.x - origin.coords.x)
    ηmin = 𝛈[1] * (first(verts).coords.x - origin.coords.x) +
           𝛈[2] * (first(verts).coords.y - origin.coords.y)
    ηmax = ηmin
    for vertex in verts
        dx = vertex.coords.x - origin.coords.x
        dy = vertex.coords.y - origin.coords.y
        τ = -𝛈[2] * dx + 𝛈[1] * dy
        η = 𝛈[1] * dx + 𝛈[2] * dy
        abs(τ) > τmax && (τmax = abs(τ))
        η < ηmin && (ηmin = η)
        η > ηmax && (ηmax = η)
    end
    padding = abs(curvature) * τmax^2 / 2
    lower, upper = ηmin - padding, ηmax + padding
    target_area == zero(target_area) && return lower
    target_area == total_area && return upper
    out = workspace.parabolic
    for _ in 1:iterations
        middle = (lower + upper) / 2
        p = Parabola(𝛈, middle, curvature, origin)
        intersect!(out, c, p)
        area = smeasure(out)
        if area < target_area
            lower = middle
        else
            upper = middle
        end
    end
    return (lower + upper) / 2
end

@testset "parabolic shift derivative" begin
    cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    origin = Point(0.5, 0.5)
    workspace = Workspace(cell)
    out = workspace.parabolic
    rng = Random.Xoshiro(13)
    for _ in 1:100
        θ = 2π * rand(rng)
        κ = 8 * (2rand(rng) - 1) * u"m^-1"
        fraction = 0.05 + 0.9rand(rng)
        η = SVector(cos(θ), sin(θ))
        target_area = fraction * smeasure(cell)
        s = GeometricVOF._parabolic_shift(cell, η, κ, origin, target_area;
            workspace=workspace)
        intersect!(out, cell, Parabola(η, s, κ, origin))
        derivative = GeometricVOF._parabolic_buffer_shift_derivative(out)
        δ = 1e-6u"m"
        finite_difference = (smeasure(Parabola(η, s + δ, κ, origin), cell;
                workspace=workspace) -
            smeasure(Parabola(η, s - δ, κ, origin), cell;
                workspace=workspace)) / (2δ)
        @test isapprox(derivative, finite_difference; rtol=1e-5,
            atol=1e-8u"m")
    end
end

@testset "parabolic shift agrees with bisection reference" begin
    hex_vertices = [(0.5 + 0.5cos(2π * k / 6), 0.5 + 0.5sin(2π * k / 6))
        for k in 0:5]
    shapes = (
        (Quadrangle((0, 0), (1, 0), (1, 1), (0, 1)), Point(0.5, 0.5)),
        (Triangle((0, 0), (1, 0), (0, 1)), Point(0.4, 0.3)),
        (Ngon(hex_vertices...), Point(0.5, 0.5)),
        (Quadrangle((0, 0), (1, 0), (1, 0.1), (0, 0.1)), Point(0.5, 0.05)),
    )
    rng = Random.Xoshiro(17)
    workspace = Workspace(shapes[1][1])
    cases = Tuple{Any,SVector{2},Any,Any,Any}[]
    for index in 1:2000
        cell, origin = shapes[mod1(index, 4)]
        h = sqrt(ustrip(smeasure(cell)))
        θ = 2π * rand(rng)
        κ = 8 / h * (2rand(rng) - 1) * u"m^-1"
        if index % 50 == 0
            fraction = index % 100 == 0 ? 1e-9 : 1 - 1e-9
        else
            fraction = 0.001 + 0.998rand(rng)
        end
        push!(cases, (cell, SVector(cos(θ), sin(θ)), κ, origin,
            fraction * smeasure(cell)))
    end
    # Extreme fractions next to flat-area stretches of the bracket.
    for fraction in (1e-9, 1 - 1e-9), (cell, origin) in shapes,
        θ in (0.0, 0.3, 1.1, 2.2), κ_value in (-8.0, -2.0, 0.0, 2.0, 8.0)
        h = sqrt(ustrip(smeasure(cell)))
        push!(cases, (cell, SVector(cos(θ), sin(θ)),
            κ_value / h * u"m^-1", origin, fraction * smeasure(cell)))
    end
    for (cell, η, κ, origin, target_area) in cases
        s = GeometricVOF._parabolic_shift(cell, η, κ, origin, target_area;
            workspace=workspace)
        reference = _reference_parabolic_shift(cell, η, κ, origin, target_area;
            workspace=workspace)
        cell_size = sqrt(ustrip(smeasure(cell)))
        @test abs(ustrip(s - reference)) ≤ 1e-12 * cell_size
    end
end

struct _CountingVertices{P<:Point} <: AbstractVector{P}
    verts::Vector{P}
    entries::Base.RefValue{Int}
end
Base.size(c::_CountingVertices) = size(c.verts)
Base.IndexStyle(::Type{<:_CountingVertices}) = IndexLinear()
Base.getindex(c::_CountingVertices, i::Int) = c.verts[i]
@inline GeometricVOF._vertices(c::_CountingVertices) =
    (c.entries[] += 1; c.verts)

@testset "parabolic buffer area matches moments bitwise" begin
    cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    rng = Random.Xoshiro(37)
    workspace = Workspace(cell)
    for _ in 1:1000
        θ = 2π * rand(rng)
        κ = 10 * (2rand(rng) - 1) * u"m^-1"
        s = 1.5 * (2rand(rng) - 1) * u"m"
        origin = Point(rand(rng), rand(rng))
        p = Parabola(SVector(cos(θ), sin(θ)), s, κ, origin)
        out = workspace.parabolic
        intersect!(out, cell, p)
        @test ustrip(smeasure(out)) === ustrip(moments(out)[1])
    end
end

@testset "parabolic shift warm start at extreme fractions" begin
    hex_vertices = [(0.5 + 0.5cos(2π * k / 6), 0.5 + 0.5sin(2π * k / 6))
        for k in 0:5]
    shapes = (
        (Quadrangle((0, 0), (1, 0), (1, 1), (0, 1)), Point(0.5, 0.5)),
        (Triangle((0, 0), (1, 0), (0, 1)), Point(0.4, 0.3)),
        (Ngon(hex_vertices...), Point(0.5, 0.5)),
        (Quadrangle((0, 0), (1, 0), (1, 0.1), (0, 0.1)), Point(0.5, 0.05)),
    )
    rng = Random.Xoshiro(29)
    workspace = Workspace(shapes[1][1])
    for index in 1:3000
        cell, origin = shapes[mod1(index, 4)]
        h = sqrt(ustrip(smeasure(cell)))
        θ = 2π * rand(rng)
        η = SVector(cos(θ), sin(θ))
        κ = 8 / h * (2rand(rng) - 1) * u"m^-1"
        magnitude = 1e-12 * 10.0^(3rand(rng))
        fraction = isodd(index) ? magnitude : 1 - magnitude
        target_area = fraction * smeasure(cell)
        reference = _reference_parabolic_shift(cell, η, κ, origin,
            target_area; workspace=workspace)
        verts = GeometricVOF._vertices(cell)
        τmax = zero(first(verts).coords.x - origin.coords.x)
        ηmin = η[1] * (first(verts).coords.x - origin.coords.x) +
               η[2] * (first(verts).coords.y - origin.coords.y)
        ηmax = ηmin
        for vertex in verts
            dx = vertex.coords.x - origin.coords.x
            dy = vertex.coords.y - origin.coords.y
            τ = -η[2] * dx + η[1] * dy
            value = η[1] * dx + η[2] * dy
            abs(τ) > τmax && (τmax = abs(τ))
            value < ηmin && (ηmin = value)
            value > ηmax && (ηmax = value)
        end
        padding = abs(κ) * τmax^2 / 2
        width = (ηmax + padding) - (ηmin - padding)
        guess = reference + (2rand(rng) - 1) * 0.01 * width
        counting = _CountingVertices(collect(verts), Ref(0))
        s = GeometricVOF._parabolic_shift(counting, η, κ, origin, target_area;
            workspace=workspace, guess=guess)
        cell_size = sqrt(ustrip(smeasure(cell)))
        @test abs(ustrip(s - reference)) ≤ 1e-12 * cell_size
        @test counting.entries[] <
            3 + 2 * GeometricVOF._PARABOLIC_SHIFT_MAXITERS
    end
end

@testset "parabolic shift supports Float32 cells" begin
    cell = Quadrangle(Point(0.0f0 * u"m", 0.0f0 * u"m"),
        Point(1.0f0 * u"m", 0.0f0 * u"m"),
        Point(1.0f0 * u"m", 1.0f0 * u"m"),
        Point(0.0f0 * u"m", 1.0f0 * u"m"))
    origin = Point(0.5f0 * u"m", 0.5f0 * u"m")
    η = SVector(cos(0.3), sin(0.3))
    κ = -2.0u"m^-1"
    target_area = 0.3 * smeasure(cell)
    s = GeometricVOF._parabolic_shift(cell, η, κ, origin, target_area)
    @test isfinite(ustrip(s))
    @test isapprox(smeasure(Parabola(η, s, κ, origin), cell), target_area;
        rtol=1e-5)
end

@testset "warm shift cache resets per reconstruction" begin
    mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
    cells = collect(mesh)
    central = cells[5]
    stencil_cells = view(mesh, 1:9)
    stencil_areas = smeasure.(stencil_cells)
    origin = Point(0.0, 0.0)
    κ = -0.5u"m^-1"
    initial = PlanarHS(SVector(1.0, 0.0), 0u"m")
    function fractions_and_moment(θ, s)
        curve = Parabola(SVector(cos(θ), sin(θ)), s * u"m", κ, origin)
        fractions = [smeasure(curve, c) / smeasure(c) for c in cells]
        return fractions, moments(curve, central)[2]
    end
    θ1, s1 = 5.925347446154999, 0.03635932010247322
    θ2, s2 = 5.529231309384302, 0.11449245855506719
    fractions1, moment1 = fractions_and_moment(θ1, s1)
    fractions2, moment2 = fractions_and_moment(θ2, s2)

    pmof_run(workspace, fractions, moment) =
        pmof(initial, fractions[5], moment, κ, central;
             origin=origin, workspace=workspace)
    fresh = pmof_run(Workspace(central), fractions1, moment1)
    used_workspace = Workspace(central)
    pmof_run(used_workspace, fractions2, moment2)
    reused = pmof_run(used_workspace, fractions1, moment1)
    @test fresh.𝛈 === reused.𝛈
    @test fresh.shift === reused.shift

    plvira_run(workspace, fractions) =
        plvira(initial, fractions[5], κ, central, fractions, stencil_cells;
               areas=stencil_areas, origin=origin, workspace=workspace)
    fresh = plvira_run(Workspace(central), fractions1)
    used_workspace = Workspace(central)
    plvira_run(used_workspace, fractions2)
    reused = plvira_run(used_workspace, fractions1)
    @test fresh.𝛈 === reused.𝛈
    @test fresh.shift === reused.shift

    curve1 = Parabola([0.0, 1.0], 0.1u"m", κ, origin)
    curve2 = Parabola(SVector(cos(2.1), sin(2.1)), 0.07u"m", κ, origin)
    prost_fractions1 = [smeasure(curve1, c) / smeasure(c) for c in cells]
    prost_fractions2 = [smeasure(curve2, c) / smeasure(c) for c in cells]
    prost_run(workspace, fractions) =
        prost(initial, fractions[5], central, fractions, stencil_cells;
              areas=stencil_areas, origin=origin, workspace=workspace,
              maxiters=100)
    fresh = prost_run(Workspace(central), prost_fractions1)
    used_workspace = Workspace(central)
    prost_run(used_workspace, prost_fractions2)
    reused = prost_run(used_workspace, prost_fractions1)
    @test fresh.𝛈 === reused.𝛈
    @test fresh.shift === reused.shift
    @test fresh.curvature === reused.curvature
end

@testset "warm start reduces pmof and plvira clips" begin
    mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
    cells = collect(mesh)
    central = cells[5]
    stencil_cells = view(mesh, 1:9)
    stencil_areas = smeasure.(stencil_cells)
    origin = Point(0.0, 0.0)
    κ = -0.5u"m^-1"
    curve = Parabola(SVector(cos(5.925347446154999),
        sin(5.925347446154999)), 0.03635932010247322u"m", κ, origin)
    fractions = [smeasure(curve, c) / smeasure(c) for c in cells]
    moment = moments(curve, central)[2]
    initial = PlanarHS(SVector(1.0, 0.0), 0u"m")

    counting = _CountingVertices(collect(GeometricVOF._vertices(central)),
        Ref(0))
    pmof(initial, fractions[5], moment, κ, counting;
        origin=origin, workspace=Workspace(central))
    @test counting.entries[] ≤ 120

    counting = _CountingVertices(collect(GeometricVOF._vertices(central)),
        Ref(0))
    plvira(initial, fractions[5], κ, counting, fractions, stencil_cells;
        areas=stencil_areas, origin=origin, workspace=Workspace(central))
    @test counting.entries[] ≤ 125
end

@testset "prost falls back to curvature bounds" begin
    mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
    cells = collect(mesh)
    central = cells[5]
    stencil_cells = view(mesh, 1:9)
    stencil_areas = smeasure.(stencil_cells)
    origin = Point(0.0, 0.0)
    h = 1 / 3
    truth = Parabola(SVector(0.0, 1.0), 0.0u"m", (2 / h) * u"m^-1",
        origin)
    fractions = [smeasure(truth, c) / smeasure(c) for c in cells]
    initial = PlanarHS(SVector(0.0, 1.0), 0u"m")
    bounds = (-0.5 / h * u"m^-1", 0.5 / h * u"m^-1")
    result = prost(initial, fractions[5], central, fractions, stencil_cells;
        areas=stencil_areas, origin=origin, workspace=Workspace(central),
        curvature_bounds=bounds, maxiters=100)
    @test bounds[1] ≤ result.curvature ≤ bounds[2]

    reference_workspace = Workspace(central)
    GeometricVOF._validate_fraction(fractions[5])
    GeometricVOF._validate_stencil_lengths(fractions, stencil_cells,
        stencil_areas)
    GeometricVOF._gather_stencil!(reference_workspace, stencil_cells,
        stencil_areas)
    target_area = fractions[5] * smeasure(central)
    scale = sqrt(abs(smeasure(central)))
    θ0 = GeometricVOF.normal_to_angle(initial.𝛈)
    reference_cache =
        GeometricVOF._reset_parabolic_shift_cache!(reference_workspace).parabolic_shift
    function reference_cost_and_gradient(x)
        curve = GeometricVOF._parabola_with_area(x[1], x[2] / scale,
            target_area, central, origin; workspace=reference_workspace,
            guess=reference_cache.valid ? reference_cache.shift : nothing)
        cost, derivative_angle, derivative_curvature =
            GeometricVOF._parabolic_lvira_costfun(curve, fractions, central,
                reference_workspace)
        GeometricVOF._set_parabolic_shift_cache!(reference_workspace,
            curve.shift)
        return cost, derivative_angle, derivative_curvature / scale
    end
    objective(x) = first(reference_cost_and_gradient(x))
    function gradient!(storage, x)
        _, derivative_angle, derivative_curvature =
            reference_cost_and_gradient(x)
        storage[1] = derivative_angle
        storage[2] = derivative_curvature
        return storage
    end
    lower = [θ0 - π, ustrip(bounds[1] * scale)]
    upper = [θ0 + π, ustrip(bounds[2] * scale)]
    initial_point = [θ0, clamp(0.0, lower[2], upper[2])]
    optimized = Optim.optimize(objective, gradient!, lower, upper,
        initial_point,
        Optim.Fminbox(Optim.LBFGS(linesearch=Optim.LineSearches.BackTracking())),
        Optim.Options(iterations=100))
    minimizer = Optim.minimizer(optimized)
    reference = GeometricVOF._parabola_with_area(minimizer[1],
        minimizer[2] / scale, target_area, central, origin;
        workspace=reference_workspace,
        guess=reference_cache.valid ? reference_cache.shift : nothing)
    @test isapprox(result.𝛈, reference.𝛈; atol=1e-6)
    @test abs(ustrip(result.shift - reference.shift)) ≤ 1e-6 / h
    @test isapprox(result.curvature, reference.curvature; atol=1e-6u"m^-1")
end


# Stencils on which unconstrained L-BFGS stops without converging (the angle
# runs off by several periods); prost must fall back to the bounded search.
@testset "prost falls back when the unconstrained search does not converge" begin
    mesh = CartesianGrid((3, 3), (-1.5 + 0.37, -1.5 + 0.37), (1.0, 1.0))
    cells = collect(mesh)
    central = cells[5]
    cases = (
        # stencil 870 (curved): exact parabola, θ = 6.244836274007341, κ·h = 3.834675963937367
        (θ0=6.6987133482614745,
            fractions=[0.11585307790315524, 0.0, 0.0, 0.9878031775373286, 0.19451681525072462, 0.0, 0.2038634116516529, 0.0, 0.0]),
        # stencil 876 (curved): exact parabola, θ = 4.898648610782695, κ·h = 4.338975522481325
        (θ0=4.795047923907218,
            fractions=[0.0, 0.0, 0.0, 0.011713412733741047, 0.31365441290136287, 0.0, 0.42076748578776235, 0.9523112736806273, 0.0031786068209590512]),
        # stencil 391 (wrap): exact parabola, θ = 4.857013648313166, κ·h = 1.0726998183697287
        (θ0=7.252519789096091,
            fractions=[0.0, 0.0, 0.0, 0.5021001594897299, 0.875139785039778, 0.26224751463251905, 1.0, 1.0, 0.8568641550282653]),
    )
    for (θ0, fractions) in cases
        initial = PlanarHS(SVector(cos(θ0), sin(θ0)), 0u"m")
        curve = prost(initial, fractions[5], central, fractions, cells)
        reproduced = [smeasure(curve, cell) / smeasure(cell) for cell in cells]
        @test isapprox(reproduced[5], fractions[5]; rtol=1e-12)
        @test maximum(abs.(reproduced .- fractions)) ≤ 1e-7
    end
end
