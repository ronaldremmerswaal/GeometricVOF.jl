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
