@testset "initialize" begin
    # Trivial: all inside
    t = Triangle((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))
    for Φ ∈ [(x, y) -> x - 2u"m", (x, y) -> x ≤ 2u"m"]
        @test isapprox(smeasure(Φ, t), smeasure(t), rtol=10eps())
    end

    # Trivial: all outside
    for Φ ∈ [(x, y) -> x + 2u"m", (x, y) -> x ≤ -2u"m"]
        @test isapprox(smeasure(Φ, t), 0u"m^2", rtol=10eps())
    end

    # Linear
    for Φ ∈ [(x, y) -> x - 0.5u"m", (x, y) -> x ≤ 0.5u"m"]
        @test isapprox(smeasure(Φ, t), .5(1 - 1/4)u"m^2", rtol=10eps())
    end

    # Non-convex case
    nc = Ngon((0, 0), (1, 0), (.5, .5), (1, 1), (0, 1))
    for Φ ∈ [(x, y) -> x - .75u"m", (x, y) -> x ≤ .75u"m"]
        @test isapprox(smeasure(Φ, nc), (3/4 - 1/16)u"m^2", rtol=10eps())
    end

    # Monomial
    q = Quadrangle((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))
    for p = 1 : 5
        for Φ ∈ [(x, y) -> y - (.5 + .25(x/u"m")^p)u"m", (x, y) -> y ≤ (.5 + .25(x/u"m")^p)u"m"]
            @test isapprox(smeasure(Φ, q), (1/2 + 1/(4(p+1)))u"m^2", rtol=10eps())
        end
    end

    # Circle
    ref(t) = refine(t, TriSubdivision())
    mesh = ref(ref(ref(q)))
    R = .25u"m"
    Φcircle(x, y) = (x - .5123u"m")^2 + (y - .45u"m")^2 - R^2
    M = 0.0u"m^2"
    for c ∈ mesh
        M += smeasure(Φcircle, c)
    end

    @test isapprox(M, π * R^2, rtol=10eps())

    # Edge case: colinear to edge, but all inside
    for Φl ∈ [(x, y) -> y - (1u"m" - x), (x, y) -> y ≤ 1u"m" - x]
        @test isapprox(smeasure(Φl, t), smeasure(t), rtol=10eps())
    end

    # Edge case: colinear to edge, all outside
    for Φl ∈ [(x, y) -> -y + (1u"m" - x), (x, y) -> y > 1u"m" - x]
        @test smeasure(Φl, t) < eps()u"m^2"
    end
end

# Exact area of the intersection of the disk centred at (x0, y0) with radius R and the
# unit square, computed analytically per square edge.
function circle_square_area(x0, y0, R)
    corners = ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))
    total = 0.0
    for i in 1:4
        ax, ay = corners[i][1] - x0, corners[i][2] - y0
        bx, by = corners[mod1(i + 1, 4)][1] - x0, corners[mod1(i + 1, 4)][2] - y0
        dx, dy = bx - ax, by - ay
        A = dx^2 + dy^2
        B = 2 * (ax * dx + ay * dy)
        C = ax^2 + ay^2 - R^2
        ts = Float64[0.0, 1.0]
        disc = B^2 - 4A * C
        if disc > 0
            sq = sqrt(disc)
            for t in ((-B - sq) / (2A), (-B + sq) / (2A))
                0 < t < 1 && push!(ts, t)
            end
        end
        sort!(ts)
        for j in 1:length(ts)-1
            t1, t2 = ts[j], ts[j+1]
            px, py = ax + t1 * dx, ay + t1 * dy
            qx, qy = ax + t2 * dx, ay + t2 * dy
            mx, my = (px + qx) / 2, (py + qy) / 2
            if mx^2 + my^2 <= R^2
                total += (px * qy - py * qx) / 2
            else
                total += R^2 / 2 * atan(px * qy - py * qx, px * qx + py * qy)
            end
        end
    end
    return abs(total)
end

function refined_edge_nodes(p, nref)
    vs = Meshes.vertices(p)
    nodes = Tuple{Float64,Float64}[]
    for i in eachindex(vs)
        v1 = vs[i]
        v2 = vs[mod1(i + 1, length(vs))]
        x1, y1 = ustrip(v1.coords.x), ustrip(v1.coords.y)
        dx, dy = ustrip(v2.coords.x) - x1, ustrip(v2.coords.y) - y1
        for r in 0 : nref - 1
            push!(nodes, (x1 + (r / nref) * dx, y1 + (r / nref) * dy))
        end
    end
    return nodes
end

@testset "initialize robustness" begin
    q = Quadrangle((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))

    @testset "small circles match exact intersection area" begin
        rng = Random.Xoshiro(2)
        centres = [(-0.2 + 1.4rand(rng), -0.2 + 1.4rand(rng)) for _ in 1:200]
        nodes = refined_edge_nodes(q, 8)
        for R in (0.3, 0.4, 0.5)
            for (x0, y0) ∈ centres
                Φ(x, y) = (x - x0 * u"m")^2 + (y - y0 * u"m")^2 - (R * u"m")^2
                M = smeasure(Φ, q)
                @test 0u"m^2" - 1e-12u"m^2" ≤ M ≤ 1u"m^2" + 1e-12u"m^2"
                inside = count(node -> (node[1] - x0)^2 + (node[2] - y0)^2 ≤ R^2, nodes)
                if 0 < inside < length(nodes)
                    @test abs(ustrip(M) - circle_square_area(x0, y0, R)) ≤ 2e-3
                end
            end
        end
    end

    @testset "under-resolved discs match exact intersection area" begin
        for (x0, y0, R, expected) in ((0.6113, 0.2908, 0.3, 0.2818),
                                      (0.5779, 0.5007, 0.5, 0.757))
            Φ(x, y) = (x - x0 * u"m")^2 + (y - y0 * u"m")^2 - (R * u"m")^2
            M = smeasure(Φ, q)
            @test abs(ustrip(M) - circle_square_area(x0, y0, R)) ≤ 2e-3
            @test abs(ustrip(M) - expected) ≤ 2e-3
        end
    end

    @testset "oscillating level set uses default workspaces" begin
        Φ(x, y) = cos(2π * 8 * (x + y) / 3u"m") - 0.6
        M = smeasure(Φ, q)
        @test 0u"m^2" ≤ M ≤ 1u"m^2"
    end

    @testset "large circles match exact intersection area" begin
        rng = Random.Xoshiro(2)
        centres = [(-0.2 + 1.4rand(rng), -0.2 + 1.4rand(rng)) for _ in 1:200]
        for R in (1.0, 2.0, 3.0)
            for (x0, y0) ∈ centres
                Φ(x, y) = (x - x0 * u"m")^2 + (y - y0 * u"m")^2 - (R * u"m")^2
                M = smeasure(Φ, q)
                @test abs(ustrip(M) - circle_square_area(x0, y0, R)) ≤ 1e-8
            end
        end
    end

    @testset "regular 10-gon uses default workspaces" begin
        θ = 2π .* (0:9) ./ 10
        ng = Ngon([(0.5 + 0.4cos(t), 0.5 + 0.4sin(t)) for t in θ]...)
        Φline(x, y) = y - 0.5u"m"
        M = smeasure(Φline, ng)
        exact = (10 / 4) * 0.4^2 * sin(2π / 10) * u"m^2"
        @test isapprox(M, exact, rtol=1e-12)
    end

    @testset "growing workspace and nref validation" begin
        θ = 2π .* (0:9) ./ 10
        ng = Ngon([(0.5 + 0.4cos(t), 0.5 + 0.4sin(t)) for t in θ]...)
        Φline(x, y) = y - 0.5u"m"
        exact = (10 / 4) * 0.4^2 * sin(2π / 10) * u"m^2"
        workspace = Workspace(ng)
        @test isapprox(smeasure(Φline, ng; workspace=workspace),
            exact; rtol=1e-12)
        @test isapprox(smeasure(Φline, ng; workspace=workspace),
            exact; rtol=1e-12)
        @test_throws ArgumentError smeasure(Φline, ng; nref=0)
    end

    @testset "Bool level set matches real level set" begin
        rng = Random.Xoshiro(2)
        for _ in 1:20
            x0 = -0.2 + 1.4rand(rng)
            y0 = -0.2 + 1.4rand(rng)
            R = 1.0
            Φreal(x, y) = (x - x0 * u"m")^2 + (y - y0 * u"m")^2 - (R * u"m")^2
            Φbool(x, y) = (x - x0 * u"m")^2 + (y - y0 * u"m")^2 ≤ (R * u"m")^2
            Mr = smeasure(Φreal, q)
            Mb = smeasure(Φbool, q)
            @test abs(ustrip(Mr) - ustrip(Mb)) ≤ 1e-6
        end
    end
end
