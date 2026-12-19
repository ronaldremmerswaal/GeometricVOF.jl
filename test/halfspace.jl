@testset verbose=true "HalfSpace" begin
    @testset "intersect" begin
        t = Triangle((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))

        # Trivial: all inside
        tp = t ∩ PlanarHS([1, 0], 2u"m")
        @test tp == t

        # Trivial: all outside
        tp = t ∩ PlanarHS([-1, 0], -2u"m")
        @test isnothing(tp)

        # Quad to Quad
        c = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
        p = PlanarHS([0, 1], .5u"m")
        cp = c ∩ p
        @test cp == Quadrangle((0, 0), (1, 0), (1, .5), (0, .5))

        # The third edge of the new polygon coincides with the HalfSpace
        e1 = Segment(cp.vertices[3], cp.vertices[4])
        @test GeometricVOF._edge_normal(e1.vertices[1], e1.vertices[2]) == p.𝛈

        # Triangle to Quadrangle
        p = PlanarHS([1, 0], .5u"m")
        tp = t ∩ p
        @test tp == Quadrangle((0, 0), (.5, 0), (.5, .5), (0, 1))

        # The second edge of the new polygon coincides with the HalfSpace
        e1 = Segment(tp.vertices[2], tp.vertices[3])
        @test GeometricVOF._edge_normal(e1.vertices[1], e1.vertices[2]) == p.𝛈

        # Non-convex case
        nc = Ngon((0, 0), (1, 0), (.5, .5), (1, 1), (0, 1))
        p = PlanarHS([1, 0], .75u"m")
        ncp = nc ∩ p
        @test ncp == Ngon((0, 0), (.75, 0), (.75, .25), (.5, .5), (.75, .75), (.75, 1), (0, 1))

        # The second edge of the new polygon coincides with the HalfSpace
        e1 = Segment(ncp.vertices[2], ncp.vertices[3])
        @test GeometricVOF._edge_normal(e1.vertices[1], e1.vertices[2]) == p.𝛈

        # Edge case: colinear to edge, but all inside
        p = PlanarHS([1, 1] / √2, √.5u"m")
        tp = t ∩ p
        @test tp == t

        # Edge case: colinear to edge, but all outside
        tp = t ∩ complement(p)
        @test isnothing(tp)

        # Repeated clip vertex is a zero-length clip edge and must be ignored
        sq = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
        clip = Ngon((.2, .2), (.8, .2), (.8, .8), (.2, .8))
        clip_rep = Ngon((.2, .2), (.2, .2), (.8, .2), (.8, .8), (.2, .8))
        out = PolygonBuffer(sq; capacity=16)
        out_rep = PolygonBuffer(sq; capacity=16)
        intersect!(out, sq, clip)
        intersect!(out_rep, sq, clip_rep)
        @test isapprox(smeasure(out_rep), smeasure(out); rtol=10eps())
        @test isapprox(smeasure(out_rep), 0.36u"m^2"; rtol=10eps())
    end

    @testset "interface_index on plane" begin
        function check_interface_index(rng, ntests)
            tol = 1e-12u"m"
            checked = 0
            bad = 0
            for _ in 1:ntests
                n = rand(rng, 3:8)
                angles = sort(rand(rng, n) .* 2π)
                cx, cy, R = 1.5, -0.7, 0.4
                pts = [Point(cx + R * cos(a), cy + R * sin(a)) for a in angles]
                rot = rand(rng, 1:n)
                pts = [pts[mod1(rot + k - 1, n)] for k in 1:n]
                poly = Ngon(pts...)
                φ = 2π * rand(rng)
                η = SVector(cos(φ), sin(φ))
                kind = rand(rng, 1:4)
                if kind == 1
                    projs = [η[1] * v.coords.x + η[2] * v.coords.y for v in pts]
                    s = minimum(projs) +
                        rand(rng) * (maximum(projs) - minimum(projs))
                elseif kind == 2 || kind == 4
                    if kind == 4
                        φ2 = 2π * rand(rng)
                        η = SVector(cos(φ2), sin(φ2))
                    end
                    v = pts[rand(rng, 1:n)]
                    s = η[1] * v.coords.x + η[2] * v.coords.y
                else
                    i, j = rand(rng, 1:n), rand(rng, 1:n)
                    while j == i
                        j = rand(rng, 1:n)
                    end
                    vi, vj = pts[i], pts[j]
                    dx = ustrip(vj.coords.x - vi.coords.x)
                    dy = ustrip(vj.coords.y - vi.coords.y)
                    η = SVector(-dy, dx) / hypot(dx, dy)
                    s = η[1] * vi.coords.x + η[2] * vi.coords.y
                end
                p = PlanarHS(η, s)
                out = PolygonBuffer(poly)
                intersect!(out, poly, p)
                removed = any(v -> distance(p, v) > zero(distance(p, v)), pts)
                0 < out.nr_verts && removed || continue
                checked += 1
                ii = out.interface_index
                if ii == 0
                    bad += 1
                    continue
                end
                v1 = out.vertices[ii]
                v2 = out.vertices[mod1(ii + 1, out.nr_verts)]
                if abs(distance(p, v1)) > tol || abs(distance(p, v2)) > tol
                    bad += 1
                end
            end
            return bad, checked
        end

        bad, checked = check_interface_index(Random.Xoshiro(20261219), 5000)
        @test checked > 0
        @test bad == 0

        # Reproducer: plane through two vertices, vertex list starting at (1,1)
        sq = Quadrangle((1, 1), (0, 1), (0, 0), (1, 0))
        p = PlanarHS(SVector(1, 1) / √2, (1 / √2)u"m")
        out = PolygonBuffer(sq)
        intersect!(out, sq, p)
        ii = out.interface_index
        @test ii > 0
        @test abs(distance(p, out.vertices[ii])) ≤ 1e-12u"m"
        @test abs(distance(p, out.vertices[mod1(ii + 1, out.nr_verts)])) ≤ 1e-12u"m"
    end

    @testset "clip capacity" begin
        k = 3
        pts = [(0.0, 0.0), (1.0, 0.0)]
        for j in 0:k-1
            push!(pts, (1 - (j + 0.5) / k, 1.0))
            j < k - 1 && push!(pts, (1 - (j + 1) / k, 0.0))
        end
        comb = Ngon(pts...)
        p = PlanarHS([0, 1], 0.7u"m")
        out = PolygonBuffer(comb; capacity=32)
        intersect!(out, comb, p)
        @test out.nr_verts == 10
        @test isapprox(smeasure(out), 0.455u"m^2"; rtol=1e-12)
        small = PolygonBuffer(comb; capacity=1)
        intersect!(small, comb, p)
        @test small.nr_verts == 10
        @test isapprox(smeasure(small), 0.455u"m^2"; rtol=1e-12)
    end

    @testset "shift" begin
        c = Triangle((0., 0.), (1., 0.), (0., 1.))
        @test shift(c, [1.0, 0.0], 0.21875u"m^2") == 0.25u"m"

        # Test if shift is the inverse of measure
        N = 7
        c = Ngon([(θ == 0 ? 0 : cos(θ), sin(θ)) for θ ∈ 2π*(0:N-1)/N]...) # Pacman

        M = 10
        for θ ∈ 2π*(0:M-1)/M
            𝛈 = SVector{2}(cos(θ), sin(θ))
            shift_min, shift_max = GeometricVOF.shift_extrema(c, 𝛈)
            for s_ref ∈ range(1.2shift_min, 1.2shift_max, length=M)
                p = PlanarHS(𝛈, s_ref)

                α = smeasure(p, c)
                s_comp = shift(c, 𝛈, α)
                if α == 0u"m^2"
                    @test s_comp ≤ shift_min
                elseif α == smeasure(c)
                    @test s_comp ≥ shift_max || s_comp ≈ shift_max
                else
                    @test isapprox(s_comp, s_ref, rtol=100eps())
                end
            end
        end

        # Roundoff-sized area excursions clamp to the extreme shifts
        c = Quadrangle((3, 0), (5, 0), (5, 1), (3, 1))
        A = 2u"m^2"
        β = SVector(1.0, 0.0)
        @test shift(c, β, A * (1 + 2eps())) ≈ 5u"m"
        @test shift(c, β, -eps() * A) ≈ 3u"m"
        @test_throws DomainError shift(c, β, 1.01A)
    end

    @testset "large offsets" begin
        h = 1e-2u"m"
        area = h^2
        n = SVector(cos(0.7), sin(0.7))
        for X in (0, 1, 1e2, 1e4)
            x0 = X * u"m"
            y0 = X * u"m"
            cell = Quadrangle((x0, y0), (x0 + h, y0),
                (x0 + h, y0 + h), (x0, y0 + h))
            bx = [BigFloat(ustrip(v.coords.x)) for v in cell.vertices]
            by = [BigFloat(ustrip(v.coords.y)) for v in cell.vertices]
            ref_area = sum(bx[i] * by[mod1(i + 1, 4)] -
                by[i] * bx[mod1(i + 1, 4)] for i in 1:4) / 2
            rel = abs(BigFloat(ustrip(smeasure(cell))) - ref_area) / abs(ref_area)
            @test rel ≤ 1e-13

            buf = PolygonBuffer(cell)
            copy!(buf, cell)
            rel_buf = abs(BigFloat(ustrip(smeasure(buf))) - ref_area) / abs(ref_area)
            @test rel_buf ≤ 1e-13

            s = shift(cell, n, 0.3 * area)
            frac = smeasure(PlanarHS(n, s), cell) / area
            @test isapprox(frac, 0.3; atol=1e-9)
        end
    end
end

function _shift_case_measure(cell, normal, s, workspace)
    return GeometricVOF._smeasure_planar(PlanarHS(normal, s), cell, workspace)
end

function _cell_diameter(cell)
    vertices = collect(GeometricVOF._vertices(cell))
    diameter = 0.0
    for i in eachindex(vertices), j in eachindex(vertices)
        dx = ustrip(vertices[i].coords.x - vertices[j].coords.x)
        dy = ustrip(vertices[i].coords.y - vertices[j].coords.y)
        diameter = max(diameter, hypot(dx, dy))
    end
    return diameter
end

function _shift_case_check(cell, normal, fraction, workspace)
    area = smeasure(cell)
    target = fraction * area
    s = shift(cell, normal, target; workspace=workspace)
    clipped = _shift_case_measure(cell, normal, s, workspace)
    area_error = abs(ustrip(clipped - target))
    projs = sort([normal[1] * v.coords.x + normal[2] * v.coords.y
        for v in GeometricVOF._vertices(cell)])
    tol = GeometricVOF._coord_tol(GeometricVOF._point_type(cell))
    diameter = _cell_diameter(cell)
    # A cut edge parameter within tol of a vertex snaps that intersection to
    # the vertex. Check the final line and, conservatively, a probe line at a
    # vertex projection or bracket midpoint when two projections are within
    # 2*tol*diameter. Moving one cut endpoint by at most tol*diameter changes
    # the clipped area by at most tol*diameter^2/2; the measured sweep stayed
    # below 0.14*tol*diameter^2, so the tighter tol*diameter^2/4 bound is used.
    snap_affected = any(
        abs(ustrip(normal[1] * v.coords.x + normal[2] * v.coords.y - s)) ≤
        tol * diameter for v in GeometricVOF._vertices(cell))
    if !snap_affected
        for j in 1:length(projs)-1
            if ustrip(projs[j + 1] - projs[j]) ≤ 2 * tol * diameter
                snap_affected = true
                break
            end
        end
    end
    area_ok = if snap_affected
        area_error ≤ tol * diameter^2 / 4
    else
        area_error ≤ 1e-13 * ustrip(area)
    end
    bracket_ok = false
    offset_tol = 1e-13u"m"
    if projs[1] - offset_tol ≤ s ≤ projs[end] + offset_tol
        errors = [ustrip(_shift_case_measure(cell, normal, p, workspace) -
            target) for p in projs]
        error_tol = 1e-12 * ustrip(area)
        for j in 1:length(projs)-1
            if projs[j] - offset_tol ≤ s ≤ projs[j + 1] + offset_tol &&
               errors[j] ≤ error_tol && errors[j + 1] ≥ -error_tol
                bracket_ok = true
                break
            end
        end
    end
    return s, area_ok, bracket_ok
end

@testset "shift root selection" begin
    central = Triangle(Point(0.1875u"m", 0.5u"m"),
        Point(0.25u"m", 0.5625u"m"),
        Point(0.1875u"m", 0.5625u"m"))
    normal = SVector(0.7071067811865478, 0.7071067811865472)
    target = 0.5 * smeasure(central)
    workspace = Workspace(central)
    s = shift(central, normal, target; workspace=workspace)
    projs = sort([normal[1] * v.coords.x + normal[2] * v.coords.y
        for v in GeometricVOF._vertices(central)])
    @test projs[2] ≤ s ≤ projs[3]
    @test abs(ustrip(_shift_case_measure(central, normal, s, workspace) -
        target)) ≤ 1e-13 * ustrip(smeasure(central))

    tri_unit = Triangle(Point(0u"m", 0u"m"), Point(1u"m", 0u"m"),
        Point(0.5u"m", (sqrt(3) / 2)u"m"))
    tri_right = Triangle(Point(0u"m", 0u"m"), Point(1u"m", 0u"m"),
        Point(0u"m", 1u"m"))
    square = Quadrangle(Point(0u"m", 0u"m"), Point(1u"m", 0u"m"),
        Point(1u"m", 1u"m"), Point(0u"m", 1u"m"))
    hexagon = Ngon([Point((0.5 + 0.5cos(2π * k / 6))u"m",
        (0.5 + 0.5sin(2π * k / 6))u"m") for k in 0:5]...)
    thin = Quadrangle(Point(0u"m", 0u"m"), Point(1u"m", 0u"m"),
        Point(1u"m", 0.1u"m"), Point(0u"m", 0.1u"m"))
    shapes = (tri_unit, tri_right, square, hexagon, thin)
    rng = Random.Xoshiro(20261219)
    for cell in shapes
        workspace = Workspace(cell)
        for _ in 1:20000
            θ = 2π * rand(rng)
            normal = SVector(cos(θ), sin(θ))
            fraction = 1e-12 + (1 - 2e-12) * rand(rng)
            _, area_ok, bracket_ok =
                _shift_case_check(cell, normal, fraction, workspace)
            @test area_ok
            @test bracket_ok
        end
        for k in 0:7,
            offset in (0.0, 1e-16, -1e-16, 1e-12, -1e-12, 1e-8, -1e-8)
            θ = k * π / 4 + offset
            normal = SVector(cos(θ), sin(θ))
            area = smeasure(cell)
            vertex_fractions = Float64[]
            for vertex in GeometricVOF._vertices(cell)
                proj = normal[1] * vertex.coords.x +
                       normal[2] * vertex.coords.y
                fraction = ustrip(_shift_case_measure(cell, normal, proj,
                    workspace) / area)
                if 1e-12 < fraction < 1 - 1e-12
                    push!(vertex_fractions, fraction)
                end
            end
            for fraction in unique(vcat(vertex_fractions,
                [0.5, 1e-10, 1 - 1e-10]))
                _, area_ok, bracket_ok =
                    _shift_case_check(cell, normal, fraction, workspace)
                @test area_ok
                @test bracket_ok
            end
        end
    end
end
