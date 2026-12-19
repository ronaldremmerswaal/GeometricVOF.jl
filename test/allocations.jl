function _alloc_intersect!(out, cell, halfspace)
    intersect!(out, cell, halfspace)
    return @allocated intersect!(out, cell, halfspace)
end

function _alloc_intersect_buffer!(out, buffer, halfspace)
    intersect!(out, buffer, halfspace)
    return @allocated intersect!(out, buffer, halfspace)
end

function _alloc_intersect_buffer_cell!(out, buffer, cell, scratch)
    intersect!(out, buffer, cell; scratch=scratch)
    return @allocated intersect!(out, buffer, cell; scratch=scratch)
end

function _alloc_smeasure(buffer)
    smeasure(buffer)
    return @allocated smeasure(buffer)
end

function _alloc_moments(buffer)
    moments(buffer)
    return @allocated moments(buffer)
end

function _alloc_planarhs(angle, area, cell, workspace)
    PlanarHS(angle, area, cell; workspace=workspace)
    return @allocated PlanarHS(angle, area, cell; workspace=workspace)
end

function _alloc_shift(cell, normal, area, workspace)
    shift(cell, normal, area; workspace=workspace)
    return @allocated shift(cell, normal, area; workspace=workspace)
end

function _alloc_parabolic_shift(cell, normal, curvature, origin, area,
    workspace; guess=nothing)
    GeometricVOF._parabolic_shift(cell, normal, curvature, origin, area;
        workspace=workspace, guess=guess)
    return @allocated GeometricVOF._parabolic_shift(cell, normal, curvature,
        origin, area; workspace=workspace, guess=guess)
end

function _alloc_smeasure_region(region, cell, workspace)
    smeasure(region, cell; workspace=workspace)
    return @allocated smeasure(region, cell; workspace=workspace)
end

function _alloc_moments_region(region, cell, workspace)
    moments(region, cell; workspace=workspace)
    return @allocated moments(region, cell; workspace=workspace)
end

function _alloc_symmetric_difference(p1, p2, cell, workspace)
    symmetric_difference(p1, p2, cell; workspace=workspace)
    return @allocated symmetric_difference(p1, p2, cell; workspace=workspace)
end

function _alloc_smeasure_levelset(Φ::F, cell, workspace) where {F}
    smeasure(Φ, cell; workspace=workspace)
    return @allocated smeasure(Φ, cell; workspace=workspace)
end

function _alloc_symmetric_difference_levelset(Φ::F, p, cell, workspace) where {F}
    symmetric_difference(Φ, p, cell; workspace=workspace)
    return @allocated symmetric_difference(Φ, p, cell; workspace=workspace)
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
    donating_region!(out, segment, velocities, dt; area=area)
    return @allocated donating_region!(out, segment, velocities, dt; area=area)
end

function _alloc_lvira(initial, fraction, central, fractions, cells, workspace)
    lvira(initial, fraction, central, fractions, cells; workspace=workspace)
    return @allocated lvira(initial, fraction, central, fractions, cells;
        workspace=workspace)
end

function _alloc_mof(initial, fraction, first_moment, cell, workspace)
    mof(initial, fraction, first_moment, cell; workspace=workspace)
    return @allocated mof(initial, fraction, first_moment, cell; workspace=workspace)
end

function _alloc_pmof(initial, fraction, first_moment, curvature, cell, workspace)
    pmof(initial, fraction, first_moment, curvature, cell; workspace=workspace)
    return @allocated pmof(initial, fraction, first_moment, curvature, cell;
        workspace=workspace)
end

function _alloc_plvira(initial, fraction, curvature, central, fractions, cells, workspace)
    plvira(initial, fraction, curvature, central, fractions, cells;
        workspace=workspace)
    return @allocated plvira(initial, fraction, curvature, central, fractions, cells;
        workspace=workspace)
end

function _cell_variants(cell)
    buffer = PolygonBuffer(cell)
    copy!(buffer, cell)
    points = collect(vertices(cell))
    return (cell, buffer, points, Tuple(points))
end

@testset "zero allocations with warmed workspaces" begin
    quad = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    triangle = Triangle((0, 0), (1, 0), (0, 1))
    hexagon = Ngon([(0.5 + 0.5cos(2π * k / 6), 0.5 + 0.5sin(2π * k / 6))
        for k in 0:5]...)
    halfspace = PlanarHS(SVector(cos(0.61), sin(0.61)), 0.42u"m")
    halfspace2 = PlanarHS(SVector(cos(1.11), sin(1.11)), 0.21u"m")
    parabola = Parabola(SVector(0.0, 1.0), 0.4u"m", -0.4u"m^-1",
        Point(0u"m", 0u"m"))
    clip_cell = Quadrangle((0.2, 0.2), (0.8, 0.2), (0.8, 0.8), (0.2, 0.8))
    normal = SVector(cos(0.61), sin(0.61))
    angle = 0.61

    for cell in (quad, triangle, hexagon)
        area = 0.3 * smeasure(cell)
        workspace = Workspace(cell)
        out = PolygonBuffer(cell)
        @test _alloc_intersect!(out, cell, halfspace) == 0
        parser = ParabolicPolygonBuffer(cell)
        @test _alloc_intersect_parabola!(parser, cell, parabola) == 0
        for region in (halfspace, parabola)
            @test _alloc_smeasure_region(region, cell, workspace) == 0
            @test _alloc_moments_region(region, cell, workspace) == 0
        end
        @test _alloc_planarhs(angle, area, cell, workspace) == 0
        @test _alloc_shift(cell, normal, area, workspace) == 0
        @test _alloc_symmetric_difference(halfspace, halfspace2, cell, workspace) == 0
    end

    # Level-set initialization and level-set symmetric difference. The circle
    # is centred on a vertex, with radius 0.6 of the area-equivalent cell size
    # sqrt(2A), so the trusted height-function path is taken for all shapes.
    quad_ws = Workspace(quad)
    quad_center = first(vertices(quad))
    quad_R2 = 0.6^2 * 2 * ustrip(smeasure(quad)) * u"m"^2
    quad_cx, quad_cy = quad_center.coords.x, quad_center.coords.y
    quad_real(x, y) = (x - quad_cx)^2 + (y - quad_cy)^2 - quad_R2
    quad_bool(x, y) = (x - quad_cx)^2 + (y - quad_cy)^2 ≤ quad_R2
    @test _alloc_smeasure_levelset(quad_real, quad, quad_ws) == 0
    @test _alloc_smeasure_levelset(quad_bool, quad, quad_ws) == 0
    @test _alloc_symmetric_difference_levelset(quad_real, halfspace, quad,
        quad_ws) == 0
    @test _alloc_symmetric_difference_levelset(quad_bool, halfspace, quad,
        quad_ws) == 0

    inferred_real = @inferred smeasure(quad_real, quad; workspace=quad_ws)
    inferred_bool = @inferred smeasure(quad_bool, quad; workspace=quad_ws)
    @test isa(inferred_real, typeof(smeasure(quad)))
    @test isa(inferred_bool, typeof(smeasure(quad)))

    for cell in (triangle, hexagon)
        ws = Workspace(cell)
        center = first(vertices(cell))
        cx, cy = center.coords.x, center.coords.y
        R2 = 0.6^2 * 2 * ustrip(smeasure(cell)) * u"m"^2
        Φreal(x, y) = (x - cx)^2 + (y - cy)^2 - R2
        Φbool(x, y) = (x - cx)^2 + (y - cy)^2 ≤ R2
        @test _alloc_smeasure_levelset(Φreal, cell, ws) == 0
        @test _alloc_smeasure_levelset(Φbool, cell, ws) == 0
        @test _alloc_symmetric_difference_levelset(Φreal, halfspace, cell,
            ws) == 0
        @test _alloc_symmetric_difference_levelset(Φbool, halfspace, cell,
            ws) == 0
    end

    shift_cell = Quadrangle(Point(0u"m", 0u"m"), Point(1u"m", 0u"m"),
        Point(1u"m", 1u"m"), Point(0u"m", 1u"m"))
    shift_origin = Point(0.5u"m", 0.5u"m")
    shift_curvature = -2.0u"m^-1"
    shift_area = 0.37 * smeasure(shift_cell)
    shift_workspace = Workspace(shift_cell)
    @test _alloc_parabolic_shift(shift_cell, normal, shift_curvature,
        shift_origin, shift_area, shift_workspace) == 0
    shift_guess = 0.1u"m"
    @test _alloc_parabolic_shift(shift_cell, normal, shift_curvature,
        shift_origin, shift_area, shift_workspace; guess=shift_guess) == 0
    @test (@inferred GeometricVOF._parabolic_shift(shift_cell, normal,
        shift_curvature, shift_origin, shift_area; workspace=shift_workspace,
        guess=shift_guess)) isa typeof(shift_guess)

    buffer = PolygonBuffer(quad)
    copy!(buffer, quad)
    out = PolygonBuffer(quad)
    scratch = PolygonBuffer(quad)
    @test _alloc_intersect_buffer!(out, buffer, halfspace) == 0
    @test _alloc_intersect_buffer_cell!(out, buffer, clip_cell, scratch) == 0
    @test _alloc_smeasure(buffer) == 0
    @test _alloc_moments(buffer) == 0

    U = u"m/s"
    dt = 0.1 * u"m" / U
    segment = Segment((0, 0), (0, 1))
    velocities = (U * [1.0, 0.0], U * [1.0, 0.0])
    donating_out = PolygonBuffer(eltype(segment.vertices))
    @test _alloc_donating_region!(donating_out, segment, velocities, dt) == 0
    @test _alloc_donating_region_area!(donating_out, segment, velocities, dt,
        0.125u"m^2") == 0

    mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
    cells = collect(mesh)
    grid_view = view(mesh, 1:9)
    central = cells[5]
    reference = PlanarHS(SVector(cos(0.73), sin(0.73)), 0.12u"m")
    fractions = [smeasure(reference, cell) / smeasure(cell) for cell in cells]
    initial = PlanarHS(SVector(cos(1.2), sin(1.2)), 0u"m")

    lvira_workspace = Workspace(central)
    @test _alloc_lvira(initial, fractions[5], central, fractions, cells,
        lvira_workspace) == 0
    @test _alloc_lvira(initial, fractions[5], central, fractions, grid_view,
        lvira_workspace) == 0

    flat_points = collect(vertices(cells[1]))
    for cell in cells[2:end]
        append!(flat_points, vertices(cell))
    end
    cell_views = [view(flat_points, 4k - 3:4k) for k in 1:9]
    view_fractions = [smeasure(reference, cell) / smeasure(cell) for cell in cell_views]
    view_workspace = Workspace(cell_views[5])
    @test _alloc_lvira(initial, view_fractions[5], cell_views[5], view_fractions,
        cell_views, view_workspace) == 0

    # lvira also for triangle and hexagon central cells, with a real stencil of
    # translated copies and fractions from an off-centre reference plane.
    shape_reference = PlanarHS(SVector(cos(0.61), sin(0.61)), 0.42u"m")
    translations = ((dx, dy) for dy in (0.5, 0.0, -0.5) for dx in (-0.5, 0.0, 0.5))
    for shape in (triangle, hexagon)
        stencil_cells = map(collect(translations)) do (dx, dy)
            pts = [Point(v.coords.x + dx * u"m", v.coords.y + dy * u"m")
                for v in vertices(shape)]
            shape isa Triangle ? Triangle(pts...) : Ngon(pts...)
        end
        stencil_fractions = [smeasure(shape_reference, c) / smeasure(c)
            for c in stencil_cells]
        central_cell = stencil_cells[5]
        @test 0 < stencil_fractions[5] < 1
        @test _alloc_lvira(initial, stencil_fractions[5], central_cell,
            stencil_fractions, stencil_cells, Workspace(central_cell)) == 0
    end

    mof_workspace = Workspace(central)
    @test _alloc_mof(initial, fractions[5], moments(reference, central)[2],
        central, mof_workspace) == 0

    stencil_curve = Parabola(SVector(0.0, 1.0), 0.1u"m", -0.5u"m^-1",
        Point(0u"m", 0u"m"))
    curve_fractions = [smeasure(stencil_curve, cell) / smeasure(cell)
        for cell in cells]
    curve_area = smeasure(stencil_curve, central)
    curve_moment = moments(stencil_curve, central)[2]
    pmof_workspace = Workspace(central)
    @test _alloc_pmof(PlanarHS(SVector(1.0, 0.0), 0u"m"), curve_area / smeasure(central),
        curve_moment, stencil_curve.curvature, central, pmof_workspace) == 0

    plvira_workspace = Workspace(central)
    @test _alloc_plvira(PlanarHS(SVector(1.0, 0.0), 0u"m"), curve_fractions[5],
        stencil_curve.curvature, central, curve_fractions, cells,
        plvira_workspace) == 0
end

function _region_approx(a::PlanarHS, b::PlanarHS)
    return isapprox(a.𝛈, b.𝛈; rtol=1e-13) &&
           isapprox(a.shift, b.shift; rtol=1e-13)
end

function _region_approx(a::Parabola, b::Parabola)
    return isapprox(a.𝛈, b.𝛈; rtol=1e-13) &&
           isapprox(a.shift, b.shift; rtol=1e-13) &&
           isapprox(a.curvature, b.curvature; rtol=1e-13) &&
           isapprox(a.origin.coords.x, b.origin.coords.x; rtol=1e-13) &&
           isapprox(a.origin.coords.y, b.origin.coords.y; rtol=1e-13)
end

@testset "generic cells agree with Ngon" begin
    cell = Quadrangle((0, 0), (1, 0), (1, 1), (0, 1))
    variants = _cell_variants(cell)
    p1 = PlanarHS(SVector(cos(0.61), sin(0.61)), 0.42u"m")
    p2 = PlanarHS(SVector(cos(1.11), sin(1.11)), 0.21u"m")
    parabola = Parabola(SVector(0.0, 1.0), 0.4u"m", -0.4u"m^-1",
        Point(0u"m", 0u"m"))
    normal = SVector(cos(0.61), sin(0.61))
    area = 0.37u"m^2"
    clip_cell = Quadrangle((0.2, 0.2), (0.8, 0.2), (0.8, 0.8), (0.2, 0.8))

    mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
    cells = collect(mesh)
    central = cells[5]
    reference = PlanarHS(SVector(cos(0.73), sin(0.73)), 0.12u"m")
    fractions = [smeasure(reference, c) / smeasure(c) for c in cells]
    initial = PlanarHS(SVector(cos(1.2), sin(1.2)), 0u"m")
    stencil_curve = Parabola(SVector(0.0, 1.0), 0.1u"m", -0.5u"m^-1",
        Point(0u"m", 0u"m"))
    curve_fractions = [smeasure(stencil_curve, c) / smeasure(c) for c in cells]

    planarhs_results = map(variants) do c
        PlanarHS(0.61, area, c; workspace=Workspace(c))
    end
    shift_results = map(variants) do c
        shift(c, normal, area; workspace=Workspace(c))
    end
    sm_hs = map(variants) do c
        smeasure(p1, c; workspace=Workspace(c))
    end
    mom_hs = map(variants) do c
        moments(p1, c; workspace=Workspace(c))
    end
    sm_par = map(variants) do c
        smeasure(parabola, c; workspace=Workspace(c))
    end
    mom_par = map(variants) do c
        moments(parabola, c; workspace=Workspace(c))
    end
    sd_results = map(variants) do c
        symmetric_difference(p1, p2, c; workspace=Workspace(c))
    end
    cell_sm = map(variants) do c
        smeasure(c)
    end
    cell_mom = map(variants) do c
        moments(c)
    end
    convenience_hs = map(variants) do c
        out = intersect(c, p1)
        isnothing(out) ? nothing : (nvertices(out), smeasure(out))
    end
    convenience_par = map(variants) do c
        out = intersect(c, parabola)
        isnothing(out) ? nothing : (nvertices(out), moments(out))
    end
    intersect_hs = map(variants) do c
        out = PolygonBuffer(c)
        intersect!(out, c, p1)
        (nvertices(out), smeasure(out))
    end
    intersect_par = map(variants) do c
        out = ParabolicPolygonBuffer(c)
        intersect!(out, c, parabola)
        (nvertices(out), moments(out))
    end
    intersect_poly = map(variants) do c
        out = PolygonBuffer(c)
        intersect!(out, c, clip_cell; scratch=PolygonBuffer(c))
        (nvertices(out), smeasure(out))
    end
    lvira_results = map(variants) do c
        lvira(initial, fractions[5], c, fractions, cells;
            workspace=Workspace(c))
    end
    mof_results = map(variants) do c
        mof(initial, fractions[5], moments(reference, c)[2], c;
            workspace=Workspace(c))
    end
    curve_fraction = smeasure(stencil_curve, cell) / smeasure(cell)
    curve_moment = moments(stencil_curve, cell)[2]
    pmof_results = map(variants) do c
        pmof(PlanarHS(SVector(1.0, 0.0), 0u"m"), curve_fraction, curve_moment,
            stencil_curve.curvature, c; workspace=Workspace(c))
    end
    plvira_results = map(variants) do c
        plvira(PlanarHS(SVector(1.0, 0.0), 0u"m"), curve_fractions[5],
            stencil_curve.curvature, c, curve_fractions, cells;
            workspace=Workspace(c))
    end
    prost_results = map(variants) do c
        prost(PlanarHS(SVector(1.0, 0.0), 0u"m"), curve_fractions[5], c,
            curve_fractions, cells; curvature_bounds=(-1u"m^-1", 1u"m^-1"),
            maxiters=50, workspace=Workspace(c))
    end

    for i in 2:4
        @test _region_approx(planarhs_results[1], planarhs_results[i])
        @test isapprox(shift_results[1], shift_results[i]; rtol=1e-13)
        @test isapprox(sm_hs[1], sm_hs[i]; rtol=1e-13)
        @test isapprox(mom_hs[1][1], mom_hs[i][1]; rtol=1e-13)
        @test isapprox(mom_hs[1][2], mom_hs[i][2]; rtol=1e-13)
        @test isapprox(sm_par[1], sm_par[i]; rtol=1e-13)
        @test isapprox(mom_par[1][1], mom_par[i][1]; rtol=1e-13)
        @test isapprox(mom_par[1][2], mom_par[i][2]; rtol=1e-13)
        @test isapprox(sd_results[1], sd_results[i]; rtol=1e-13)
        @test isapprox(cell_sm[1], cell_sm[i]; rtol=1e-13)
        @test isapprox(cell_mom[1][1], cell_mom[i][1]; rtol=1e-13)
        @test isapprox(cell_mom[1][2], cell_mom[i][2]; rtol=1e-13)
        @test convenience_hs[1][1] == convenience_hs[i][1]
        @test isapprox(convenience_hs[1][2], convenience_hs[i][2]; rtol=1e-13)
        @test convenience_par[1][1] == convenience_par[i][1]
        @test isapprox(convenience_par[1][2][1], convenience_par[i][2][1]; rtol=1e-13)
        @test isapprox(convenience_par[1][2][2], convenience_par[i][2][2]; rtol=1e-13)
        @test intersect_hs[1][1] == intersect_hs[i][1]
        @test isapprox(intersect_hs[1][2], intersect_hs[i][2]; rtol=1e-13)
        @test intersect_par[1][1] == intersect_par[i][1]
        @test isapprox(intersect_par[1][2][1], intersect_par[i][2][1]; rtol=1e-13)
        @test isapprox(intersect_par[1][2][2], intersect_par[i][2][2]; rtol=1e-13)
        @test intersect_poly[1][1] == intersect_poly[i][1]
        @test isapprox(intersect_poly[1][2], intersect_poly[i][2]; rtol=1e-13)
        @test _region_approx(lvira_results[1], lvira_results[i])
        @test _region_approx(mof_results[1], mof_results[i])
        @test _region_approx(pmof_results[1], pmof_results[i])
        @test _region_approx(plvira_results[1], plvira_results[i])
        @test _region_approx(prost_results[1], prost_results[i])
    end
end
