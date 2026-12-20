function _outer2(a, b)
    return SMatrix{2,2}(a[1] * b[1], a[1] * b[2],
        a[2] * b[1], a[2] * b[2])
end

function _check_far_origin(poly, area, central_second, centroid, far)
    d = SVector(centroid.coords.x - far.coords.x,
        centroid.coords.y - far.coords.y)
    got_area, first, second = @inferred second_moments(poly, far)
    @test isapprox(got_area, area; rtol=1e-13)
    @test all(isapprox.(first, area * d; rtol=1e-12, atol=1e-12 * u"m^3"))
    expected = central_second + area * _outer2(d, d)
    @test all(isapprox.(second, expected; rtol=1e-12, atol=1e-12 * u"m^4"))
end

function _triangle_fan_second_moments(points, origin)
    ox = origin.coords.x
    oy = origin.coords.y
    rel = [SVector(p.coords.x - ox, p.coords.y - oy) for p in points]
    a = rel[1]
    area = zero(a[1] * a[2])
    first = SVector(zero(area * a[1]), zero(area * a[2]))
    xx = zero(area * area)
    yy = zero(area * area)
    xy = zero(area * area)
    for index in 2:length(rel)-1
        p1 = rel[1]
        p2 = rel[index]
        p3 = rel[index + 1]
        signed_area = ((p2[1] - p1[1]) * (p3[2] - p1[2]) -
            (p2[2] - p1[2]) * (p3[1] - p1[1])) / 2
        s = p1 + p2 + p3
        area += signed_area
        first += (signed_area / 3) * s
        xx += (signed_area / 12) *
            (p1[1]^2 + p2[1]^2 + p3[1]^2 + s[1]^2)
        yy += (signed_area / 12) *
            (p1[2]^2 + p2[2]^2 + p3[2]^2 + s[2]^2)
        xy += (signed_area / 12) *
            (p1[1] * p1[2] + p2[1] * p2[2] + p3[1] * p3[2] +
                s[1] * s[2])
    end
    return area, first, SMatrix{2,2}(xx, xy, xy, yy)
end

function _random_simple_polygon(rng, n, convex)
    angles = sort!(2π .* rand(rng, n))
    radii = convex ? ones(n) : 0.35 .+ 0.9 .* rand(rng, n)
    scale = 0.25 + 1.25 * rand(rng)
    cx = 2 * (rand(rng) - 0.5)
    cy = 2 * (rand(rng) - 0.5)
    return [Point(cx + scale * r * cos(θ), cy + scale * r * sin(θ))
        for (θ, r) in zip(angles, radii)]
end

function _alloc_second_moments(c, origin)
    second_moments(c, origin)
    return @allocated second_moments(c, origin)
end

function _argument_error_message(f)
    try
        f()
        return nothing
    catch error
        return error isa ArgumentError ? error.msg : nothing
    end
end

@testset "second moments" begin
    @testset "closed forms" begin
        square = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
        center = Point(0.5, 0.5)
        area, first, second = @inferred second_moments(square, center)
        @test isapprox(area, 1.0 * u"m^2"; rtol=1e-14)
        @test all(isapprox.(first, SVector(0.0 * u"m^3", 0.0 * u"m^3");
            atol=1e-13 * u"m^3"))
        square_second = SMatrix{2,2}((1 / 12) * u"m^4", 0.0 * u"m^4",
            0.0 * u"m^4", (1 / 12) * u"m^4")
        @test all(isapprox.(second, square_second; rtol=1e-13,
            atol=1e-13 * u"m^4"))

        _check_far_origin(square, 1.0 * u"m^2", square_second, center,
            Point(10.0, -7.0))

        triangle = Triangle((0, 0), (1, 0), (0, 1))
        triangle_centroid = Point(1 / 3, 1 / 3)
        tri_area, tri_first, tri_second =
            @inferred second_moments(triangle, triangle_centroid)
        @test isapprox(tri_area, 0.5 * u"m^2"; rtol=1e-14)
        @test all(isapprox.(tri_first, SVector(0.0 * u"m^3", 0.0 * u"m^3");
            atol=1e-13 * u"m^3"))
        tri_central_second = SMatrix{2,2}((1 / 36) * u"m^4",
            (-1 / 72) * u"m^4", (-1 / 72) * u"m^4", (1 / 36) * u"m^4")
        @test all(isapprox.(tri_second, tri_central_second; rtol=1e-13,
            atol=1e-13 * u"m^4"))

        _check_far_origin(triangle, 0.5 * u"m^2", tri_central_second,
            triangle_centroid, Point(10.0, -7.0))
    end

    @testset "random polygons match the triangle fan" begin
        rng = Random.Xoshiro(20241220)
        origin = Point(0.3, -0.4)
        for index in 1:200
            n = rand(rng, 3:12)
            points = _random_simple_polygon(rng, n, isodd(index))
            cell = Ngon(points...)
            area, first, second = @inferred second_moments(cell, origin)
            ref_area, ref_first, ref_second =
                _triangle_fan_second_moments(points, origin)
            extent = maximum(points) do p
                max(abs(p.coords.x - origin.coords.x),
                    abs(p.coords.y - origin.coords.y))
            end
            @test isapprox(area, ref_area; rtol=1e-12,
                atol=1e-12 * extent^2)
            @test all(isapprox.(first, ref_first; rtol=1e-12,
                atol=1e-12 * extent^3))
            @test all(isapprox.(second, ref_second; rtol=1e-12,
                atol=1e-12 * extent^4))
        end
    end

    @testset "change of origin" begin
        cell = Ngon((0.1, 0.2), (1.4, -0.3), (1.7, 0.9), (0.8, 1.3), (0.2, 0.8))
        origin = Point(0.4, 0.1)
        d = SVector(0.7 * u"m", -1.3 * u"m")
        shifted = Point(origin.coords.x + d[1], origin.coords.y + d[2])
        area, first, second = @inferred second_moments(cell, origin)
        area2, first2, second2 = @inferred second_moments(cell, shifted)
        @test isapprox(area2, area; rtol=1e-13)
        expected_first = first - area * d
        expected_second = second - _outer2(first, d) - _outer2(d, first) +
            area * _outer2(d, d)
        @test all(isapprox.(first2, expected_first; rtol=1e-12,
            atol=1e-12 * u"m^3"))
        @test all(isapprox.(second2, expected_second; rtol=1e-12,
            atol=1e-12 * u"m^4"))
    end

    @testset "reversed orientation" begin
        points = [(0.1, 0.2), (1.4, -0.3), (1.7, 0.9), (0.8, 1.3), (0.2, 0.8)]
        origin = Point(0.4, 0.1)
        forward = Ngon(points...)
        backward = Ngon(reverse(points)...)
        area, first, second = @inferred second_moments(forward, origin)
        rev_area, rev_first, rev_second =
            @inferred second_moments(backward, origin)
        @test isapprox(rev_area, -area; rtol=1e-13)
        @test all(isapprox.(rev_first, -first; rtol=1e-12,
            atol=1e-12 * u"m^3"))
        @test all(isapprox.(rev_second, -second; rtol=1e-12,
            atol=1e-12 * u"m^4"))
    end

    @testset "agreement with moments" begin
        square = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
        plane = PlanarHS(SVector(cos(0.4), sin(0.4)), 0.35u"m")
        clip = PolygonBuffer(square)
        intersect!(clip, square, plane)
        far = Point(10.0, -7.0)
        for cell in (square, clip)
            area, first, _ = second_moments(cell, far)
            ref_area, ref_first = moments(cell)
            origin_vector = SVector(far.coords.x, far.coords.y)
            @test isapprox(area, ref_area; rtol=1e-13)
            @test all(isapprox.(first, ref_first - ref_area * origin_vector;
                rtol=1e-12, atol=1e-12 * u"m^3"))
        end
    end

    @testset "input kinds, Float32, inference and allocations" begin
        cell = Ngon((0.1, 0.1), (1.2, 0.0), (1.5, 0.8), (0.7, 1.3), (0.0, 0.9))
        origin = Point(0.4, 0.3)
        buffer = PolygonBuffer(cell)
        copy!(buffer, cell)
        points = collect(vertices(cell))
        variants = (cell, buffer, points, Tuple(points))
        base = @inferred second_moments(cell, origin)
        for variant in variants
            result = @inferred second_moments(variant, origin)
            @test isapprox(result[1], base[1]; rtol=1e-13)
            @test all(isapprox.(result[2], base[2]; rtol=1e-13,
                atol=1e-13 * u"m^3"))
            @test all(isapprox.(result[3], base[3]; rtol=1e-13,
                atol=1e-13 * u"m^4"))
            @test _alloc_second_moments(variant, origin) == 0
        end

        float_points = [Point(Float32(x) * u"m", Float32(y) * u"m")
            for p in points for (x, y) in ((ustrip(p.coords.x), ustrip(p.coords.y)),)]
        float_cell = Ngon(float_points...)
        float_buffer = PolygonBuffer(float_cell)
        copy!(float_buffer, float_cell)
        float_origin = Point(0.4f0 * u"m", 0.3f0 * u"m")
        float_variants = (float_cell, float_buffer, float_points,
            Tuple(float_points))
        for variant in float_variants
            farea, ffirst, fsecond = @inferred second_moments(variant,
                float_origin)
            @test farea isa Quantity{Float32}
            @test ffirst isa SVector{2,<:Quantity{Float32}}
            @test fsecond isa SMatrix{2,2,<:Quantity{Float32}}
            @test unit(farea) == u"m^2"
            @test unit(ffirst[1]) == u"m^3"
            @test unit(fsecond[1]) == u"m^4"
            @test isapprox(farea, base[1]; rtol=1e-5)
            @test all(isapprox.(ffirst, base[2]; rtol=1e-5,
                atol=1e-4 * u"m^3"))
            @test all(isapprox.(fsecond, base[3]; rtol=1e-5,
                atol=1e-4 * u"m^4"))
            @test _alloc_second_moments(variant, float_origin) == 0
        end
    end

    @testset "fewer than three vertices and parabolic buffers" begin
        cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
        origin = Point(0.5, 0.5)
        full = @inferred second_moments(cell, origin)
        points = collect(vertices(cell))
        zero_inputs = (
            PolygonBuffer(cell),
            similar(points, 0),
            points[1:1],
            points[1:2],
            Tuple(points[1:1]),
            Tuple(points[1:2]),
            (),
        )
        for input in zero_inputs
            result = @inferred second_moments(input, origin)
            @test typeof(result) == typeof(full)
            @test result[1] == zero(full[1])
            @test result[2] == zero(full[2])
            @test result[3] == zero(full[3])
        end

        planar = ParabolicPolygonBuffer(cell)
        for vertex in vertices(cell)
            GeometricVOF._push_vertex!(planar, vertex)
        end
        @test !any(planar.parabolic_faces[1:planar.nr_verts])
        planar_result = @inferred second_moments(planar, origin)
        @test isapprox(planar_result[1], full[1]; rtol=1e-13)
        @test all(isapprox.(planar_result[2], full[2]; rtol=1e-13,
            atol=1e-13 * u"m^3"))
        @test all(isapprox.(planar_result[3], full[3]; rtol=1e-13,
            atol=1e-13 * u"m^4"))
        @test _alloc_second_moments(planar, origin) == 0

        curve = Parabola(SVector(0.0, 1.0), 0.4u"m", -0.4u"m^-1",
            Point(0u"m", 0u"m"))
        curved = ParabolicPolygonBuffer(cell)
        intersect!(curved, cell, curve)
        @test any(curved.parabolic_faces[1:curved.nr_verts])
        @test_throws ArgumentError second_moments(curved, origin)
        @test _argument_error_message(() -> second_moments(curved, origin)) ==
            "second_moments supports planar polygons only"

        complement = ParabolicPolygonBuffer(cell)
        for vertex in vertices(cell)
            GeometricVOF._push_vertex!(complement, vertex)
        end
        complement.complement = true
        @test_throws ArgumentError second_moments(complement, origin)
        @test _argument_error_message(() -> second_moments(complement, origin)) ==
            "second_moments supports planar polygons only"
    end
end
