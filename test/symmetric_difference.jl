@testset "symmetric_difference" begin
    @testset "Φ Δ p" begin
        # Exact: Δ = zero
        c = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
        p = PlanarHS([0, 1], .5u"m")
        Φ(x, y) = y - .5u"m"
        @test symmetric_difference(Φ, p, c) == 0u"m^2"

        # Bool-valued level sets use logical negation
        Φb(x, y) = y ≤ .5u"m"
        @test isapprox(symmetric_difference(Φb, p, c), 0u"m^2";
            atol=1e-14u"m^2")

        # Simple: Δ is difference between planes
        p = PlanarHS([0, 1], .4u"m")
        @test isapprox(symmetric_difference(Φ, p, c), .1u"m^2", rtol=10eps())
        @test isapprox(symmetric_difference(Φb, p, c), .1u"m^2", rtol=10eps())

        p = PlanarHS([0, -1], -.5u"m")
        @test isapprox(symmetric_difference(Φ, p, c), 1u"m^2", rtol=10eps())
        @test isapprox(symmetric_difference(Φb, p, c), 1u"m^2", rtol=10eps())

        # Nontrivial: planar approximation to parabola (correct volume)
        f(x, ε) = .5u"m" + ε * (x - .5u"m")^2/u"m" - ε * u"m" / 12
        p = PlanarHS([0, 1], .5u"m")
        for ε ∈ 10. .^(-4 : -1)
            Φε(x, y) = y - f(x, ε)
            xs = 1/2 - 1/√12
            @test isapprox(symmetric_difference(Φε, p, c), ε * (4/3 * xs^3 - 2xs^2 +
                2/3 * xs - 1/24 + 1/8 - 1/12)u"m^2", rtol=10eps()/ε)
        end
    end

    @testset "centimetre inputs" begin
        m = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
        cm = Quadrangle((0u"cm", 0u"cm"), (100u"cm", 0u"cm"),
            (100u"cm", 100u"cm"), (0u"cm", 100u"cm"))
        Φm(x, y) = y - .5u"m"
        Φcm(x, y) = y - 50u"cm"
        pm = PlanarHS([0, 1], .4u"m")
        pcm = PlanarHS([0, 1], 40u"cm")

        sd_m = symmetric_difference(Φm, pm, m)
        sd_cm = symmetric_difference(Φcm, pcm, cm)
        @test unit(sd_cm) == u"cm^2"
        @test isapprox(uconvert(u"cm^2", sd_cm), uconvert(u"cm^2", sd_m);
            rtol=10eps())
        @test isapprox(uconvert(u"cm^2", sd_cm), 1000u"cm^2"; rtol=10eps())

        sm_m = smeasure(Φm, m)
        sm_cm = smeasure(Φcm, cm)
        @test unit(sm_cm) == u"cm^2"
        @test isapprox(uconvert(u"cm^2", sm_cm), uconvert(u"cm^2", sm_m);
            rtol=10eps())
        @test isapprox(uconvert(u"cm^2", sm_cm), 5000u"cm^2"; rtol=10eps())
    end

    @testset "p1 Δ p2" begin
        # Exact: Δ = zero
        c = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
        p1 = PlanarHS([0, 1], .5u"m")
        @test symmetric_difference(p1, p1, c) == 0u"m^2"

        # Simple: Δ is difference between planes
        p2 = PlanarHS([0, 1], .4u"m")
        @test isapprox(symmetric_difference(p1, p2, c), .1u"m^2", rtol=10eps())

        p2 = PlanarHS([0, -1], -.5u"m")
        @test isapprox(symmetric_difference(p1, p2, c), 1u"m^2", rtol=10eps())
    end
end
