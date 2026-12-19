@testset "stable 2D API" begin
    @test isdefined(GeometricVOF, :lvira)

    square = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    plane = PlanarHS([1, 0], .5u"m")

    # Normals are immutable/static even when callers provide a Vector.
    @test plane.𝛈 isa SVector{2, Int}
    @test GeometricVOF.normal(plane) === plane.𝛈

    # The convenience and reusable-workspace paths agree.
    workspace = StaticNgon(square)
    clipped = intersect!(workspace, square, plane)
    @test clipped === workspace
    @test smeasure(plane, square) == smeasure(workspace)
    @test capacity(workspace) ≥ 5
    @test_throws ArgumentError intersect!(StaticNgon(square, 4), square, plane)

    # Shift inversion respects the coordinate unit rather than assuming metres.
    cm_square = Quadrangle((0u"cm", 0u"cm"), (100u"cm", 0u"cm"),
        (100u"cm", 100u"cm"), (0u"cm", 100u"cm"))
    cm_plane = PlanarHS(SVector(1.0, 0.0), 50u"cm")
    @test smeasure(cm_plane, cm_square) == 5000u"cm^2"
    @test shift(cm_square, SVector(1.0, 0.0), 5000u"cm^2") == 50u"cm"

    # The default scratch sizes scale with the input polygon.
    nverts = 40
    large = Ngon([(cos(θ), sin(θ)) for θ in range(0, 2π; length=nverts + 1)[1:end-1]]...)
    large_plane = PlanarHS(SVector(cos(.4), sin(.4)), 0u"m")
    target = .37smeasure(large)
    computed = shift(large, large_plane.𝛈, target)
    @test isapprox(smeasure(PlanarHS(large_plane.𝛈, computed), large), target; rtol=1e-12)

    negative = Quadrangle((-3, -2), (-1, -2), (-1, -1), (-3, -1))
    @test GeometricVOF.shift_extrema(negative, SVector(1.0, 0.0)) == (-3u"m", -1u"m")
end
