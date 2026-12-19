@testset "public exports and extension" begin
    expected = [:GeometricVOF, :PlanarHS, :Parabola, :PolygonBuffer,
        :ParabolicPolygonBuffer, :Workspace, :nvertices, :normal, :complement,
        :distance, :smeasure, :moments, :symmetric_difference, :shift, :lvira,
        :mof, :pmof, :plvira, :prost, :donating_region, :donating_region!]
    @test sort(names(GeometricVOF)) == sort(expected)
    @test Base.get_extension(GeometricVOF, :GeometricVOFOptimExt) !== nothing
end

@testset "stable 2D API" begin
    @test isdefined(GeometricVOF, :lvira)

    square = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    plane = PlanarHS([1, 0], .5u"m")

    # Normals are immutable/static even when callers provide a Vector.
    @test plane.𝛈 isa SVector{2, Int}
    @test GeometricVOF.normal(plane) === plane.𝛈

    # The convenience and reusable-workspace paths agree.
    workspace = PolygonBuffer(square)
    clipped = intersect!(workspace, square, plane)
    @test clipped === workspace
    @test smeasure(plane, square) == smeasure(workspace)
    @test nvertices(workspace) == 4
    small = PolygonBuffer(square; capacity=1)
    intersect!(small, square, plane)
    @test isapprox(smeasure(small), 0.5u"m^2"; rtol=10eps())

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

@testset "empty buffer measure type" begin
    cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    empty = PolygonBuffer(cell)
    filled = PolygonBuffer(cell)
    copy!(filled, cell)
    @test empty.nr_verts == 0
    m_empty = @inferred smeasure(empty)
    m_filled = @inferred smeasure(filled)
    @test typeof(m_empty) == typeof(m_filled)
    @test m_empty == zero(m_filled)
    @test m_filled == 1u"m^2"

    cm_cell = Quadrangle((0u"cm", 0u"cm"), (100u"cm", 0u"cm"),
        (100u"cm", 100u"cm"), (0u"cm", 100u"cm"))
    cm_empty = PolygonBuffer(eltype(cm_cell.vertices))
    m_cm_empty = @inferred smeasure(cm_empty)
    m_cm_filled = @inferred smeasure(cm_cell)
    @test typeof(m_cm_empty) == typeof(m_cm_filled)
    @test m_cm_empty == zero(m_cm_filled)
    @test isapprox(uconvert(u"cm^2", m_cm_filled), 10000u"cm^2"; rtol=10eps())
end
