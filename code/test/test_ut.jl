@testset "Sigma weights sum to one" begin
    α = 1e-3
    κ = 0.5
    β = 0.5


    @testset "Sane scaling parameters" begin
        α = 1e-3
        κ = 0
        β = 2
        sw = SigmaVectors(zeros(6), Diagonal(ones(6)), α, κ, β)
        @test sum(sw.W) ≈ 1.0
    end

    @testset "Weird scaling parameters" begin
        sw = SigmaVectors(zeros(6), Diagonal(ones(6)), α, κ, β)
        @test sum(sw.W) ≈ 1.0
    end

    @testset "Random mean" begin
        sw = SigmaVectors(rand(6), Diagonal(ones(6)), α, κ, β)
        @test sum(sw.W) ≈ 1.0
    end

    @testset "Random covariance" begin
        # Note that covariance needs to be symmetric and positive definite 
        mat = rand(6, 6)
        P = mat * mat' + Diagonal(ones(6))
        sw = SigmaVectors(zeros(6), P, α, κ, β)
        @test sum(sw.W) ≈ 1.0
    end

    @testset "From Distributions.jl" begin
        dist = MvNormal(zeros(6), I)
        sw = SigmaVectors(mean(dist), cov(dist), α, κ, β)
        @test sum(sw.W) ≈ 1.0
    end

end

@testset "Propagation" begin
    x0 = [1000.0e3, 2000.0e3, 3000.0e3, 1000.0, 5000.0, 10000.0]
    x0nospeed = [1000.0e3, 2000.0e3, 3000.0e3, 0.0, 0.0, 0.0]
    covmat = Diagonal(ones(6))

    # Velocity uncertainty can't be 0, otherwise the matrix doesn't have sqrt()
    covmatnospeed = Diagonal([ones(3); fill(1e-10, 3)])

    @testset "Keplerian propagation changes the distribution" begin
        fm = ForceModel(GM_EARTH, (), Val(true))

        dist = run_ut(fm, x0, covmat, 1000)
        @test norm(mean(dist) - x0) > 1000.0
        @test norm(cov(dist) - covmat) > 1.0
    end


    @testset "Very short orbital case matches sufficient Monte Carlo samples" begin
        Δt = 60
        nsamples = 100000

        # A sufficiently short Keplerian problem looks very linear
        dist = run_ut(EARTH_FM_WITH_J2_NEWTON, x0, covmat, Δt)

        # Monte-Carlo samples
        start_dist = MvNormal(x0, covmat)
        samples = rand(start_dist, nsamples)
        samples_svec = reinterpret(SVector{6,eltype(samples)}, vec(samples))
        samples_mc = run_monte_carlo(EARTH_FM_WITH_J2_NEWTON, samples_svec, Δt)

        # Flatten to a conventional matrix 
        samples_mc_mat = reduce(hcat, samples_mc)

        μ_mc = vec(mean(samples_mc_mat, dims = 2))
        P_mc = cov(samples_mc_mat, dims = 2)

        @test μ_mc ≈ mean(dist) rtol = 1e-6

        rel_error = norm(cov(dist) - P_mc) / norm(P_mc)
        @test rel_error < 0.02

    end
end

@testset "Corrected-linear UT on a quadratic map" begin
    μ = [0.2]
    P = fill(0.04, 1, 1)
    Δt = 0.1
    dist = run_ut_cl((v, dt) -> v .+ dt .* v .^ 2, μ, P, Δt; α = 1.0, κ = 2.0, β = 0.0)

    # In one dimension with L+λ=3, the sigma points match E[η⁴]=3P².
    # The corrected-linear covariance is the raw moment about f(μ),
    # M = (1+2Δt μ)²P + 3Δt²P², while its mean retains c=Δt P.
    expected_M = (1 + 2Δt * μ[1])^2 * P[1] + 3Δt^2 * P[1]^2
    expected_μ = μ[1] + Δt * (μ[1]^2 + P[1])
    @test cov(dist)[1] ≈ expected_M
    @test mean(dist)[1] ≈ expected_μ
    @test mean(dist) ≈ dist.μ_lin + dist.C
end
