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
        @test GeometricVOF.normal(e1) == p.𝛈

        # Triangle to Quadrangle
        p = PlanarHS([1, 0], .5u"m")
        tp = t ∩ p
        @test tp == Quadrangle((0, 0), (.5, 0), (.5, .5), (0, 1))

        # The second edge of the new polygon coincides with the HalfSpace
        e1 = Segment(tp.vertices[2], tp.vertices[3])
        @test GeometricVOF.normal(e1) == p.𝛈

        # Non-convex case
        nc = Ngon((0, 0), (1, 0), (.5, .5), (1, 1), (0, 1))
        p = PlanarHS([1, 0], .75u"m")
        ncp = nc ∩ p
        @test ncp == Ngon((0, 0), (.75, 0), (.75, .25), (.5, .5), (.75, .75), (.75, 1), (0, 1))

        # The second edge of the new polygon coincides with the HalfSpace
        e1 = Segment(ncp.vertices[2], ncp.vertices[3])
        @test GeometricVOF.normal(e1) == p.𝛈

        # Edge case: colinear to edge, but all inside
        p = PlanarHS([1, 1] / √2, √.5u"m")
        tp = t ∩ p
        @test tp == t

        # Edge case: colinear to edge, but all outside
        tp = t ∩ complement(p)
        @test isnothing(tp)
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
    end
end
