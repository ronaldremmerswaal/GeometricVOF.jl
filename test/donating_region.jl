_vertex_velocities(s, u) = (u(to(s.vertices[1])...), u(to(s.vertices[2])...))

@testset "donating_region" begin
    U = u"m/s"
    L = u"m"
    T = L / U

    dt = .1T

    # Trivial case
    s = Segment((0, 0), (0, 1))
    u = (x, y) -> U * [1., 0.]
    dr = donating_region(s, _vertex_velocities(s, u), dt)
    @test dr == Quadrangle((0, 0), (0, 1), (-dt / T, 1), (-dt / T, 0))

    # Fix the reference volume (but no adjustment needed)
    α_ref = .1L^2
    dr = donating_region(s, _vertex_velocities(s, u), dt; area=α_ref)
    @test smeasure(dr) == α_ref
    @test dr == Pentagon((0, 0), (0, 1), (-dt / T, 1), (-dt / T, .5), (-dt / T, 0))

    # Fix the reference volume (adjustment needed)
    α_ref = .125L^2
    dr = donating_region(s, _vertex_velocities(s, u), dt; area=α_ref)
    @test smeasure(dr) == α_ref
    @test dr ≈ Pentagon((0, 0), (0, 1), (-dt / T, 1), (-1.5dt / T, .5), (-dt / T, 0))

    # Slightly less trivial case
    s = Segment((0, 0), (0, 1))
    u = (x, y) -> U * [1., 1.]
    dr = donating_region(s, _vertex_velocities(s, u), dt)
    @test dr == Quadrangle((0, 0), (0, 1), (-dt / T, 1 - dt / T), (-dt / T, -dt / T))

    # Fix the reference volume (but no adjustment needed)
    α_ref = .1L^2
    dr = donating_region(s, _vertex_velocities(s, u), dt; area=α_ref)
    @test smeasure(dr) ≈ α_ref
    @test dr == Pentagon((0, 0), (0, 1), (-dt / T, 1 - dt / T), ((-dt / T, .5 - dt / T)), (-dt / T, -dt / T))

    # Fix the reference volume (adjustment needed)
    α_ref = .125L^2
    dr = donating_region(s, _vertex_velocities(s, u), dt; area=α_ref)
    @test smeasure(dr) == α_ref

    # Nontrivial case
    u = (x, y) -> U * [-.1 + sin(x/L) * cos(3y/L), sin((x + y) / L)]
    s = Segment((0, 0), (.3, .2))
    dr = donating_region(s, _vertex_velocities(s, u), dt)
    @test isa(dr, Quadrangle)

    α_ref = 6E-3L^2
    dr = donating_region(s, _vertex_velocities(s, u), dt; area=α_ref)
    @test isapprox(smeasure(dr), α_ref, rtol=10eps())

    # Trivial, but opposite sign
    s = Segment((0, 0), (0, 1))
    u = (x, y) -> U * [-1., 0.]

    # Fix the reference volume (but no adjustment needed)
    α_ref = -.1L^2
    dr = donating_region(s, _vertex_velocities(s, u), dt; area=α_ref)
    @test smeasure(dr) == α_ref
    @test dr == Pentagon((0, 0), (0, 1), (dt / T, 1), (dt / T, .5), (dt / T, 0))

    # Fix the reference volume (adjustment needed)
    α_ref = -.125L^2
    dr = donating_region(s, _vertex_velocities(s, u), dt; area=α_ref)
    @test smeasure(dr) == α_ref
    @test dr ≈ Pentagon((0, 0), (0, 1), (dt / T, 1), (1.5dt / T, .5), (dt / T, 0))

    # Self-intersection case
    s = Segment((0, 0), (0, 1))
    u = (x, y) -> U * [y/L-0.5, 0.]
    dr = donating_region(s, _vertex_velocities(s, u), dt)
    @test smeasure(dr) == 0L^2

    # Fix the reference volume (but no adjustment needed)
    α_ref = 0L^2
    dr = donating_region(s, _vertex_velocities(s, u), dt; area=α_ref)
    @test smeasure(dr) == 0L^2

    # Fix the reference volume (adjustment needed)
    α_ref = 0.01L^2
    dr = donating_region(s, _vertex_velocities(s, u), dt; area=α_ref)
    @test smeasure(dr) ≈ α_ref
end

@testset "donating_region degenerate" begin
    U = u"m/s"
    L = u"m"
    T = L / U
    dt = .1T

    # interface_index is reset even when no volume correction is requested
    s = Segment((0, 0), (0, 1))
    velo = [U * [1.0, 0.0], U * [1.0, 0.0]]
    buf = PolygonBuffer(eltype(s.vertices); capacity=8)
    buf.interface_index = 7
    donating_region!(buf, s, velo, dt)
    @test buf.interface_index == 0
    @test buf.nr_verts == 4

    # Collapsing swept edge: zero length, volume correction is skipped
    velo_collapse = [U * [0.0, -5.0], U * [0.0, 5.0]]
    dr = donating_region(s, velo_collapse, dt; area=0.01L^2)
    @test dr isa Quadrangle
    @test length(dr.vertices) == 4
    @test all(v -> isfinite(ustrip(v.coords.x)) &&
        isfinite(ustrip(v.coords.y)), dr.vertices)
    @test isfinite(ustrip(smeasure(dr)))
end
