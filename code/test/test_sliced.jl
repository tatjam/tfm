# test_sliced.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------

using Random: MersenneTwister
using Statistics: mean, var, quantile
using LinearAlgebra: norm, I

rng = MersenneTwister(7)

@testset "1D statistics" begin
    u = [1.0, 2.0, 3.0, 4.0]
    v = [5.0, 6.0, 7.0, 8.0]
    @test wasserstein1(u, v) == 4.0                    # pure shift
    @test wasserstein1(u, u) == 0.0
    @test wasserstein1(u, vcat(u, [100.0])) > 0.0      # unequal sizes path
    @test ks_statistic(u, v) == 1.0                    # disjoint supports
    @test ks_statistic(u, u) == 0.0
    # KS of [1,2] vs [1,3]: ECDFs differ by 0.5 at t=2
    @test ks_statistic([1.0, 2.0], [1.0, 3.0]) == 0.5
    # fully tied values: ECDFs equal everywhere
    @test ks_statistic([1.0, 1.0], [1.0]) == 0.0
end

@testset "Permutation KS is calibrated" begin
    # H0: identical distributions -> p should be roughly uniform, not tiny
    ps = [ks_permutation_test(randn(rng, 300), randn(rng, 300); n_perm = 300, rng = rng).p
          for _ = 1:20]
    @test count(<(0.01), ps) <= 2
    # H0 false: strong shift -> minimal p-value
    res = ks_permutation_test(randn(rng, 300), randn(rng, 300) .+ 3; n_perm = 300, rng = rng)
    @test res.D > 0.8
    @test res.p <= 1 / 301
end

@testset "Sliced diagnostics: known answers" begin
    d, n = 4, 4000
    dirs = slice_directions(d, 32; rng = rng)

    # Same distribution: everything near zero, flat rank histogram
    X = randn(rng, d, n)
    Y = randn(rng, d, n)
    r0 = compare_samples(X, Y; dirs = dirs, n_perm = 200, rng = rng)
    @test r0.sliced_w1 < 0.05
    @test r0.moments.mean_shift < 0.2
    @test r0.moments.cov_rel_error < 0.1
    @test r0.ks.p_median > 0.05
    # rank histogram roughly flat: no bin holds more than ~2x expectation
    @test maximum(r0.rank_hist) < 2 * (n / size(r0.rank_hist, 1))

    # Pure mean shift along coordinate 1: detected, and quantile deviations
    # have the right sign along e1 but not along e2
    X2 = randn(rng, d, n) .+ [2.0, 0.0, 0.0, 0.0]
    e1 = zeros(d, 2); e1[1, 1] = 1.0; e1[2, 2] = 1.0
    r1 = compare_samples(X2, Y; dirs = e1, n_perm = 200, rng = rng)
    @test r1.sliced_w1 > 0.5
    @test r1.ks.p[1] <= 1 / 201          # along the shift
    @test r1.ks.p[2] > 0.01              # orthogonal to the shift
    @test r1.panel.quantile_dev[3, 1] > 1.5   # median deviation along e1
    @test abs(r1.panel.quantile_dev[3, 2]) < 0.25
    @test r1.moments.mean_shift > 1.5

    # Variance inflation: cov error large, mean shift ~ 0, bell-shaped rank hist
    # (truth lands in the middle of the over-dispersed model)
    X3 = randn(rng, d, n) .* 2.0
    r3 = compare_samples(X3, Y; dirs = dirs, n_perm = 200, rng = rng)
    @test r3.moments.cov_rel_error > 0.5
    @test r3.moments.mean_shift < 0.3
    edge = r3.rank_hist[1, :] .+ r3.rank_hist[end, :]
    center = sum(r3.rank_hist[4:7, :])
    @test sum(edge) + center > 0
    @test center > 10 * sum(edge)

    # Skewness gap: skewed model vs symmetric truth
    X4 = randn(rng, d, n) .+ 1.2 .* abs.(randn(rng, d, n))
    r4 = compare_samples(X4, Y; dirs = dirs, n_perm = 200, rng = rng)
    @test r4.moments.skew_gap > 0.1
end

@testset "Sliced W1 sanity" begin
    # Sliced W1 between identical samples is zero
    X = randn(rng, 3, 500)
    @test sliced_wasserstein(X, X, slice_directions(3, 16; rng = rng)) < 1e-12
    # Monotone in shift size
    Y1 = randn(rng, 3, 500)
    Y2 = Y1 .+ 0.5
    Y3 = Y1 .+ 2.0
    w1 = sliced_wasserstein(Y1, Y1 .+ 0.1, 16; rng = rng)
    w2 = sliced_wasserstein(Y1, Y2, 16; rng = rng)
    w3 = sliced_wasserstein(Y1, Y3, 16; rng = rng)
    @test w1 < w2 < w3
end
