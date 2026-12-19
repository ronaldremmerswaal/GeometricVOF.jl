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
