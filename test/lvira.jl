@testset "lvira_derivative" begin
    # Test if the derivative of the LVIRA cost function is correct
    R = 0.3u"m"
    Φ(x, y) = x^2 + y^2 - R^2 * (1 + .1sin(.1 + 5atan(y, x)))^2

    N = 32
    h = 1 / N
    mesh = CartesianGrid((N, N), (-.5, -.5), (h, h))

    inds = LinearIndices(size(mesh))

    αs = reshape([smeasure(Φ, c) / smeasure(c) for c ∈ mesh], (N, N))
    for i = 2 : N-1, j = 2 : N-1
        if αs[i, j] < 1E-8 || αs[i, j] > 1-1E-8
            continue
        end
        c = mesh[i, j]
        ref_vol = αs[i, j] * smeasure(c)

        localmesh = view(mesh, inds[i-1:i+1, j-1:j+1][:])
        localcmeasures = [smeasure(c) for c ∈ localmesh]
        localαs = view(αs, i-1:i+1, j-1:j+1)

        lvira_workspace = Workspace(c)
        GeometricVOF._gather_stencil!(lvira_workspace, localmesh, localcmeasures)
        f_df(θ::Real) = GeometricVOF._lvira_costfun(
            PlanarHS(θ, ref_vol, c; workspace=lvira_workspace),
            localαs, lvira_workspace, c)
        f(θ::Real) = f_df(θ)[1]
        df(θ::Real) = f_df(θ)[2]
        dh = 1E-6

        θs = 0 : 0.1 : 2π
        df_exact = [df(θ) for θ ∈ θs]
        df_num = [(f(θ + dh) - f(θ - dh)) / (2dh) for θ ∈ θs]
        @test isapprox(df_exact, df_num, rtol=1E-6)

    end


end

@testset "lvira" begin
    # Test if linear interface is reconstructed exactly
    mesh = CartesianGrid((3, 3), (-.5, -.5), (1/3, 1/3))

    M = 10
    for θ ∈ 2π*(0:M-1)/M
        𝛈 = SVector{2}(cos(θ), sin(θ))
        shift_min, shift_max = GeometricVOF.shift_extrema(mesh[5], 𝛈)
        for shift_ref ∈ range(.9shift_min, .9shift_max, length=M)
            p_ref = PlanarHS(𝛈, shift_ref)

            # Initialize reference volumes
            αs = [smeasure(p_ref, c) / smeasure(c) for c ∈ mesh]
            p0 = PlanarHS(GeometricVOF.angle_to_normal(θ + 0.7), 0u"m")
            p_recon = lvira(p0, αs[5], mesh[5], αs, view(mesh, 1:9), xatol=1E-12)

            @test isapprox(p_recon.shift, p_ref.shift, atol=1e-10u"m")
            @test isapprox(p_recon.𝛈, p_ref.𝛈, atol=1e-10)
        end
    end

    # Test accuracy of reconstruction of flower shape
    R = 0.3u"m"
    Φ(x, y) = x^2 + y^2 - R^2 * (1 + .1sin(.1 + 5atan(y, x)))^2
    sd_errs = Vector{Float64}()u"m^2"
    for N ∈ 2 .^(4 : 6)
        h = 1 / N
        mesh = CartesianGrid((N, N), (-.5, -.5), (h, h))

        inds = LinearIndices(size(mesh))

        αs = reshape([smeasure(Φ, c) / smeasure(c) for c ∈ mesh], (N, N))
        sd_err = 0u"m^2"
        for i = 2 : N-1, j = 2 : N-1
            if αs[i, j] < 1E-8 || αs[i, j] > 1-1E-8
                continue
            end
            c = mesh[i, j]
            xc = centroid(c)
            θ0 = atan(xc.coords.y, xc.coords.x) + .1
            p0 = PlanarHS(GeometricVOF.angle_to_normal(θ0), 0u"m")
            p_recon = lvira(p0, αs[i, j], c, view(αs, i-1:i+1, j-1:j+1), view(mesh, inds[i-1:i+1, j-1:j+1][:]))

            sd_err += symmetric_difference(Φ, p_recon, c)
        end

        push!(sd_errs, sd_err)
    end

    rates = log2.(sd_errs[1 : end-1] ./ sd_errs[2 : end])
    # println("Rates: ", rates)
    @test all(rates .> 1.9)
end

@testset "lvira cost excluded neighbour" begin
    mesh = CartesianGrid((3, 3), (0.0, 0.0), (1.0, 1.0))
    cs = collect(mesh)
    c_central = mesh[5]
    cmeasures = smeasure.(cs)
    p = PlanarHS(SVector(1.0, 1.0) / √2, (3.5 / √2)u"m")
    clipped = [smeasure(p, c) / smeasure(c) for c in cs]
    excluded = findall(iszero, clipped)
    @test length(excluded) == 1

    αs = copy(clipped)
    αs[excluded[1]] = 0.5
    lvira_workspace = Workspace(c_central)
    GeometricVOF._gather_stencil!(lvira_workspace, cs, cmeasures)
    err, _ = GeometricVOF._lvira_costfun(p, αs, lvira_workspace, c_central)
    ω(α) = 1 / (α * (1 - α) + 1e-2)
    hand = sum(ω(αs[i]) * ((i in excluded ? 0.0 : clipped[i]) - αs[i])^2
        for i in eachindex(cs))
    @test isapprox(err, hand; rtol=1e-12)
    @test isapprox(err, ω(0.5) * 0.5^2; rtol=1e-12)
end

@testset "lvira cost continuity" begin
    mesh = CartesianGrid((3, 3), (0.0, 0.0), (1.0, 1.0))
    cs = collect(mesh)
    c_central = mesh[5]
    cmeasures = smeasure.(cs)
    αs = fill(0.5, length(cs))
    ref_vol = 0.5 * smeasure(c_central)
    N = 4000
    Δθ = 2π / N
    ws = Workspace(c_central)
    GeometricVOF._gather_stencil!(ws, cs, cmeasures)
    costs = Vector{Float64}(undef, N)
    for k in 0:N-1
        θ = k * Δθ
        p = PlanarHS(θ, ref_vol, c_central; workspace=ws)
        costs[k + 1] = first(GeometricVOF._lvira_costfun(
            p, αs, ws, c_central))
    end
    maxjump = maximum(abs(costs[mod1(k + 1, N)] - costs[k]) for k in 1:N)
    # Observed adjacent-angle slope is ~5.7; the old skipped-cell jump is
    # ω(1/2)(1/2)^2 ≈ 0.96, i.e. a slope ≈ 610 at this Δθ.
    C = 20.0
    @test maxjump ≤ C * Δθ
end

@testset "brent_min bracket budget" begin
    f_and_df(x) = (x^2 + 1, 2x)
    x = GeometricVOF.brent_min(f_and_df, 1.0; maxiters=2, xatol=1e-10)
    @test isapprox(x, 0.0; atol=1e-10)
end


function _lvira_evaluation_count(θ0, ref_vol, αs, c, workspace)
    count = Ref(0)
    wrapped_costfun(θ::Real) = begin
        count[] += 1
        GeometricVOF._lvira_costfun(
            PlanarHS(θ, ref_vol, c; workspace=workspace), αs, workspace, c)
    end
    GeometricVOF.brent_min(wrapped_costfun, θ0; xatol=1e-8, maxiters=25,
        step_max=0.5)
    return count[]
end

@testset "lvira stops promptly on exact straight interfaces" begin
    mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
    cells = collect(mesh)
    central = cells[5]
    areas = smeasure.(cells)
    workspace = Workspace(central)
    rng = Random.Xoshiro(23)
    for _ in 1:200
        θ = 2π * rand(rng)
        normal = SVector(cos(θ), sin(θ))
        shift_min, shift_max = GeometricVOF.shift_extrema(central, normal)
        shift_ref = shift_min + (0.1 + 0.8rand(rng)) * (shift_max - shift_min)
        truth = PlanarHS(normal, shift_ref)
        fractions = [smeasure(truth, cell) / smeasure(cell) for cell in cells]
        α = fractions[5]
        f(i, j) = fractions[(j + 1) * 3 + (i + 1) + 1]
        n1 = (f(-1, 0) - f(1, 0)) / 4
        n2 = (f(0, -1) - f(0, 1)) / 4
        θ0 = atan(n2, n1)
        p0 = PlanarHS(SVector(cos(θ0), sin(θ0)), 0u"m")
        ref_vol = α * smeasure(central)
        GeometricVOF._gather_stencil!(workspace, cells, areas)
        evaluations = _lvira_evaluation_count(θ0, ref_vol, fractions,
            central, workspace)
        @test evaluations ≤ 12
        reconstructed = lvira(p0, α, central, fractions, cells;
            areas=areas, xatol=1e-8, maxiters=25, step_max=0.5,
            workspace=workspace)
        @test abs(ustrip(reconstructed.shift - truth.shift)) ≤ 1e-8
        @test abs(reconstructed.𝛈[1] * truth.𝛈[1] +
            reconstructed.𝛈[2] * truth.𝛈[2] - 1) ≤ 1e-8
    end
end

@testset "brent_min does not stop at a maximum" begin
    x = GeometricVOF.brent_min(x -> (1 + cos(x), -sin(x)), 1e-15;
        step_max=0.5)
    @test isapprox(x, π; atol=1e-6)
    @test cos(x) < 0
end

@testset "lvira recovers normal from opposite initial guess" begin
    mesh = CartesianGrid((3, 3), (-0.5, -0.5), (1 / 3, 1 / 3))
    truth = PlanarHS(SVector(1.0, 0.0), 0u"m")
    fractions = [smeasure(truth, c) / smeasure(c) for c in mesh]
    initial = PlanarHS(SVector(-1.0, 0.0), 0u"m")
    reconstructed = lvira(initial, fractions[5], mesh[5], fractions,
        view(mesh, 1:9))
    @test isapprox(reconstructed.𝛈, SVector(1.0, 0.0); atol=1e-8)
    @test abs(ustrip(reconstructed.shift)) ≤ 1e-8
end

@testset "brent_min stopping rules" begin
    count = Ref(0)
    x = GeometricVOF.brent_min(x -> (count[] += 1; (x^2, 2x)), 0.0;
        maxiters=5)
    @test x == 0.0
    @test count[] == 1
    @test GeometricVOF.brent_min(x -> (1.0, 0.0), 3; xatol=1e-8,
        step_max=1.0, maxiters=5) === 3

    count[] = 0
    x = GeometricVOF.brent_min(
        x -> (count[] += 1; ((x - 0.3)^2, 2 * (x - 0.3))),
        0.3 + 1e-12; xatol=1e-6, maxiters=5)
    @test isapprox(x, 0.3; atol=1e-12)
    @test count[] == 1

    count[] = 0
    x = GeometricVOF.brent_min(
        x -> (count[] += 1; (1.0, 2.0)),
        1e16; xatol=1e-6, maxiters=5)
    @test x == 1e16
    @test count[] == 1

    x = @test_logs (:warn, r"failed to find a bracket") GeometricVOF.brent_min(
        x -> (x^2, 2x), 1.0; xatol=1e-10, maxiters=2, step_max=0.1)
    @test isapprox(x, 0.9; atol=1e-12)
end

@testset "lvira handles a central clip without an interface face" begin
    central = Triangle(Point(0.1875u"m", 0.5u"m"),
        Point(0.25u"m", 0.5625u"m"),
        Point(0.1875u"m", 0.5625u"m"))
    h = 1 / 16
    central_vertices = [p for p in Meshes.vertices(central)]
    offsets = ((0.0, 0.0), (-h, 0.0), (h, 0.0), (0.0, -h), (0.0, h),
        (-h, -h), (-h, h), (h, -h), (h, h))
    cells = [Triangle((Point(v.coords.x + dx * u"m",
                    v.coords.y + dy * u"m") for v in central_vertices)...)
        for (dx, dy) in offsets]
    fractions = fill(0.5, length(cells))
    initial = PlanarHS(SVector(0.7071067811865478,
        0.7071067811865472), 0u"m")
    reconstructed = lvira(initial, 0.5, central, fractions, cells)
    @test reconstructed isa PlanarHS
    @test isapprox(smeasure(reconstructed, central),
        0.5 * smeasure(central); rtol=100eps())

    initial_workspace = Workspace(central)
    initial_plane = PlanarHS(GeometricVOF.normal_to_angle(initial.𝛈),
        0.5 * smeasure(central), central; workspace=initial_workspace)
    @test isapprox(smeasure(initial_plane, central),
        0.5 * smeasure(central); rtol=100eps())
    initial_clip = initial_workspace.clip
    intersect!(initial_clip, central, initial_plane)
    @test initial_clip.interface_index > 0

    workspace = Workspace(central)
    areas = smeasure.(cells)
    GeometricVOF._gather_stencil!(workspace, cells, areas)
    η = SVector(cos(π / 4), sin(π / 4))
    shift = 0.6u"m"
    p = PlanarHS(η, shift)
    clip = workspace.clip
    intersect!(clip, central, p)
    @test clip.interface_index == 0
    cost, derivative = GeometricVOF._lvira_costfun(p, fractions, workspace,
        central)
    @test isfinite(cost) && isfinite(derivative)
    δθ = 1e-6
    plus = PlanarHS(GeometricVOF.angle_to_normal(π / 4 + δθ), shift)
    minus = PlanarHS(GeometricVOF.angle_to_normal(π / 4 - δθ), shift)
    finite_difference = (first(GeometricVOF._lvira_costfun(plus, fractions,
            workspace, central)) -
        first(GeometricVOF._lvira_costfun(minus, fractions, workspace,
            central))) / (2δθ)
    @test isapprox(derivative, finite_difference; rtol=1e-5, atol=1e-8)
end
