function _translated_cell(cell, dx, dy)
    pts = map(vertices(cell)) do p
        Point(p.coords.x + dx * oneunit(p.coords.x),
            p.coords.y + dy * oneunit(p.coords.y))
    end
    return cell isa Triangle ? Triangle(pts...) : Quadrangle(pts...)
end

function _precompile_workload(cell)
    ws = Workspace(cell)
    out = PolygonBuffer(cell)
    pout = ParabolicPolygonBuffer(cell)
    normal = SVector(cos(0.61), sin(0.61))
    hs = PlanarHS(normal, 0.42u"m")
    hs2 = PlanarHS(SVector(cos(1.11), sin(1.11)), 0.21u"m")
    parabola = Parabola(SVector(0.0, 1.0), 0.4u"m", -0.4u"m^-1",
        Point(0u"m", 0u"m"))

    intersect!(out, cell, hs)
    smeasure(out)
    moments(out)
    second_moments(out, Point(0.5u"m", 0.5u"m"))
    intersect!(out, cell, cell; scratch=ws.scratch)
    intersect!(pout, cell, parabola)
    smeasure(pout)
    moments(pout)

    smeasure(hs, cell; workspace=ws)
    moments(hs, cell; workspace=ws)
    smeasure(parabola, cell; workspace=ws)
    moments(parabola, cell; workspace=ws)
    shift(cell, normal, 0.3 * smeasure(cell); workspace=ws)
    symmetric_difference(hs, hs2, cell; workspace=ws)

    Φ(x, y) = (x - 0.5u"m")^2 + (y - 0.5u"m")^2 - (0.3u"m")^2
    smeasure(Φ, cell; workspace=ws)

    cells = [_translated_cell(cell, dx, dy)
        for dy in (-1, 0, 1) for dx in (-1, 0, 1)]
    truth = PlanarHS(SVector(cos(0.73), sin(0.73)), 0.12u"m")
    fractions = [smeasure(truth, c) / smeasure(c) for c in cells]
    areas = smeasure.(cells)
    central = cells[5]
    guess = PlanarHS(SVector(cos(1.2), sin(1.2)), 0u"m")
    lvira(guess, fractions[5], central, fractions, cells;
        areas=areas, workspace=ws)
    mof(guess, fractions[5], moments(truth, central)[2], central;
        workspace=ws)

    face = Segment((0, 0), (0, 1))
    velocities = (u"m/s" * [1.0, 0.0], u"m/s" * [1.0, 0.0])
    donating = PolygonBuffer(eltype(face.vertices))
    donating_region!(donating, face, velocities, 0.1u"s";
        area=0.125u"m^2")
    return nothing
end

@compile_workload begin
    _precompile_workload(Quadrangle((0, 0), (1, 0), (1, 1), (0, 1)))
    _precompile_workload(Triangle((0, 0), (1, 0), (0, 1)))
end
