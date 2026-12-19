function _alloc_intersect!(out, cell, halfspace)
    intersect!(out, cell, halfspace)
    return @allocated intersect!(out, cell, halfspace)
end

function _alloc_intersect_buffer!(out, buffer, halfspace)
    intersect!(out, buffer, halfspace)
    return @allocated intersect!(out, buffer, halfspace)
end

function _alloc_intersect_buffer_cell!(out, buffer, cell, scratch)
    intersect!(out, buffer, cell; workspace=scratch)
    return @allocated intersect!(out, buffer, cell; workspace=scratch)
end

function _alloc_smeasure(buffer)
    smeasure(buffer)
    return @allocated smeasure(buffer)
end

function _alloc_moments(buffer)
    moments(buffer)
    return @allocated moments(buffer)
end

function _alloc_smeasure_halfspace(halfspace, cell, workspace)
    smeasure(halfspace, cell; workspace=workspace)
    return @allocated smeasure(halfspace, cell; workspace=workspace)
end

function _alloc_shift(cell, normal, area, workspace, shift_workspace)
    shift(cell, normal, area; workspace=workspace,
        shift_workspace=shift_workspace)
    return @allocated shift(cell, normal, area; workspace=workspace,
        shift_workspace=shift_workspace)
end

function _alloc_intersect_parabola!(out, cell, parabola)
    intersect!(out, cell, parabola)
    return @allocated intersect!(out, cell, parabola)
end

function _alloc_smeasure_parabola(parabola, cell, workspace)
    smeasure(parabola, cell; workspace=workspace)
    return @allocated smeasure(parabola, cell; workspace=workspace)
end

function _alloc_donating_region!(out, segment, velocities, dt)
    donating_region!(out, segment, velocities, dt)
    return @allocated donating_region!(out, segment, velocities, dt)
end

function _alloc_donating_region_area!(out, segment, velocities, dt, area)
    donating_region!(out, segment, velocities, dt; α=area)
    return @allocated donating_region!(out, segment, velocities, dt; α=area)
end

function _alloc_lvira(initial, fraction, central, fractions, cells, areas,
    workspace, shift_workspace)
    lvira(initial, fraction, central, fractions, cells, areas;
        workspace=workspace, shift_workspace=shift_workspace)
    return @allocated lvira(initial, fraction, central, fractions, cells, areas;
        workspace=workspace, shift_workspace=shift_workspace)
end

@testset "zero allocations with warmed buffers" begin
    quad = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    triangle = Triangle((0, 0), (1, 0), (0, 1))
    hexagon = Ngon([(0.5 + 0.5cos(2π * k / 6), 0.5 + 0.5sin(2π * k / 6))
        for k in 0:5]...)
    halfspace = PlanarHS(SVector(cos(0.61), sin(0.61)), 0.42u"m")

    out = PolygonBuffer(quad)
    for cell in (quad, triangle, hexagon)
        @test _alloc_intersect!(out, cell, halfspace) == 0
    end

    buffer = PolygonBuffer(quad)
    copy!(buffer, quad)
    @test _alloc_intersect_buffer!(out, buffer, halfspace) == 0

    clip_cell = Quadrangle((0.2, 0.2), (0.8, 0.2), (0.8, 0.8), (0.2, 0.8))
    scratch = PolygonBuffer(quad)
    @test _alloc_intersect_buffer_cell!(out, buffer, clip_cell, scratch) == 0
    @test _alloc_smeasure(buffer) == 0
    @test _alloc_moments(buffer) == 0
    @test _alloc_smeasure_halfspace(halfspace, quad, buffer) == 0

    shift_normal = SVector(cos(0.61), sin(0.61))
    shift_workspace = Vector{Float64}(undef, 32)
    @test _alloc_shift(quad, shift_normal, 0.37u"m^2", buffer, shift_workspace) == 0

    parabola = Parabola(SVector(0.0, 1.0), 0.4u"m", -0.4u"m^-1",
        Point(0u"m", 0u"m"))
    parabola_out = ParabolicPolygonBuffer(quad)
    @test _alloc_intersect_parabola!(parabola_out, quad, parabola) == 0
    @test _alloc_smeasure_parabola(parabola, quad, parabola_out) == 0

    U = u"m/s"
    dt = 0.1 * u"m" / U
    segment = Segment((0, 0), (0, 1))
    velocities = [U * [1.0, 0.0], U * [1.0, 0.0]]
    donating_out = PolygonBuffer(eltype(segment.vertices))
    @test _alloc_donating_region!(donating_out, segment, velocities, dt) == 0
    @test _alloc_donating_region_area!(donating_out, segment, velocities, dt,
        0.125u"m^2") == 0

    mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
    cells = collect(mesh)
    central = cells[5]
    areas = smeasure.(cells)
    reference = PlanarHS(SVector(cos(0.73), sin(0.73)), 0.12u"m")
    fractions = [smeasure(reference, cell) / smeasure(cell) for cell in cells]
    initial = PlanarHS(SVector(cos(1.2), sin(1.2)), 0u"m")
    workspace = PolygonBuffer(central)
    shift_workspace = Vector{Float64}(undef, 32)
    @test _alloc_lvira(initial, fractions[5], central, fractions, cells, areas,
        workspace, shift_workspace) == 0
end
