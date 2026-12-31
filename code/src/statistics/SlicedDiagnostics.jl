# SlicedDiagnostics.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# Statistical diagnostics for comparing two multivariate sample sets by means of
# 1D projections ("slices"). Given a model sample set X (d-by-n, one sample per
# column) and a ground-truth sample set Y (d-by-m), the functions here provide
# cheap, shape-aware two-sample diagnostics: sliced Wasserstein-1 distance,
# per-slice Kolmogorov-Smirnov statistics with permutation p-values, PIT /
# ensemble rank histograms, and basic moment comparisons.
#
# The slicing idea is that differences in distribution are exposed by projecting
# onto many directions; a single direction gives a 1D problem where distances and
# ECDF tests are exact and inexpensive.

using Statistics: mean, cov, median, quantile
using LinearAlgebra: norm, dot, cholesky, Symmetric, pinv, diag
using Random: default_rng, shuffle!

"""
    slice_directions(d, S; rng = Random.default_rng())

Generate `S` random unit directions in `R^d` as columns of a `d`-by-`S` matrix.
Directions are drawn from an isotropic normal and normalized to unit length.
"""
function slice_directions(d::Int, S::Int; rng = default_rng())
    dirs = randn(rng, d, S)
    @inbounds for j in 1:S
        nrm = norm(view(dirs, :, j))
        if nrm == 0.0
            dirs[1, j] = 1.0
            nrm = 1.0
        end
        for i in 1:d
            dirs[i, j] /= nrm
        end
    end
    return dirs
end

"""
    project(X, dirs)

Project the samples in `X` (d-by-n, one sample per column) onto the directions
given as columns of `dirs` (d-by-S). Returns an `S`-by-`n` matrix whose row `j`
contains the scalar projections of all samples onto direction `j`.
"""
function project(X::AbstractMatrix, dirs::AbstractMatrix)
    return Matrix{Float64}(dirs' * X)
end

# Evaluate the empirical quantile function of a sorted sample vector at
# probability levels p in (0,1), using linear interpolation (the same semantics
# as Statistics.quantile with default alpha/beta).
function _empirical_quantiles_sorted(sorted_x::AbstractVector{Float64}, ps::AbstractVector{Float64})
    n = length(sorted_x)
    out = Vector{Float64}(undef, length(ps))
    if n == 0
        fill!(out, NaN)
        return out
    end
    if n == 1
        fill!(out, sorted_x[1])
        return out
    end
    @inbounds for k in eachindex(ps)
        p = ps[k]
        # Statistics.quantile default: index = 1 + (n-1)*p, linear interpolation
        h = 1.0 + (n - 1) * p
        lo = clamp(floor(Int, h), 1, n)
        hi = clamp(lo + 1, 1, n)
        w = h - floor(h)
        out[k] = (1.0 - w) * sorted_x[lo] + w * sorted_x[hi]
    end
    return out
end

"""
    wasserstein1(u, v)

Exact 1D Wasserstein-1 (earth mover) distance between two sample vectors.

For equal sample sizes this is the mean absolute difference of the sorted
samples. For unequal sizes the empirical quantile functions of both samples are
evaluated on a common grid of 2048 points in (0,1) and the mean absolute
difference is returned.
"""
function wasserstein1(u::AbstractArray, v::AbstractArray)
    su = sort(Float64.(vec(collect(u))))
    sv = sort(Float64.(vec(collect(v))))
    n = length(su)
    m = length(sv)
    if n == 0 || m == 0
        return NaN
    end
    if n == m
        s = 0.0
        @inbounds for i in 1:n
            s += abs(su[i] - sv[i])
        end
        return s / n
    end
    K = 2048
    ps = collect((0.5:K-0.5) ./ K)
    qu = _empirical_quantiles_sorted(su, ps)
    qv = _empirical_quantiles_sorted(sv, ps)
    s = 0.0
    @inbounds for i in 1:K
        s += abs(qu[i] - qv[i])
    end
    return s / K
end

"""
    ks_statistic(u, v)

Two-sample Kolmogorov-Smirnov statistic D = sup_t |F_u(t) - F_v(t)| computed by
merging the two sorted sample vectors in O((n+m) log(n+m)).
"""
function ks_statistic(u::AbstractArray, v::AbstractArray)
    su = sort(Float64.(vec(collect(u))))
    sv = sort(Float64.(vec(collect(v))))
    n = length(su)
    m = length(sv)
    if n == 0 || m == 0
        return NaN
    end
    i = 1
    j = 1
    fu = 0.0
    fv = 0.0
    dmax = 0.0
    @inbounds while i <= n || j <= m
        if j > m || (i <= n && su[i] < sv[j])
            x = su[i]
            while i <= n && su[i] == x
                i += 1
            end
            fu = (i - 1) / n
        elseif i > n || sv[j] < su[i]
            x = sv[j]
            while j <= m && sv[j] == x
                j += 1
            end
            fv = (j - 1) / m
        else
            # tie: advance both groups at the same value
            x = su[i]
            while i <= n && su[i] == x
                i += 1
            end
            while j <= m && sv[j] == x
                j += 1
            end
            fu = (i - 1) / n
            fv = (j - 1) / m
        end
        d = abs(fu - fv)
        if d > dmax
            dmax = d
        end
    end
    return dmax
end

"""
    sliced_wasserstein(X, Y, dirs)

Mean 1D Wasserstein-1 distance between `X` and `Y` (d-by-n and d-by-m, samples
as columns) over the projection directions given as columns of `dirs`.
"""
function sliced_wasserstein(X::AbstractMatrix, Y::AbstractMatrix, dirs::AbstractMatrix)
    S = size(dirs, 2)
    s = 0.0
    @inbounds for j in 1:S
        dir = view(dirs, :, j)
        u = Vector{Float64}(undef, size(X, 2))
        v = Vector{Float64}(undef, size(Y, 2))
        for i in eachindex(u)
            u[i] = dot(dir, view(X, :, i))
        end
        for i in eachindex(v)
            v[i] = dot(dir, view(Y, :, i))
        end
        s += wasserstein1(u, v)
    end
    return s / S
end

"""
    sliced_wasserstein(X, Y, S; rng = Random.default_rng())

Mean 1D Wasserstein-1 distance over `S` random projection directions generated
with `slice_directions`.
"""
function sliced_wasserstein(X::AbstractMatrix, Y::AbstractMatrix, S::Int; rng = default_rng())
    d = size(X, 1)
    dirs = slice_directions(d, S; rng = rng)
    return sliced_wasserstein(X, Y, dirs)
end

"""
    slice_panel(X, Y, dirs; quantiles = [0.01, 0.1, 0.5, 0.9, 0.99])

Compute per-slice diagnostics for `X` (model, d-by-n) and `Y` (truth, d-by-m)
along the directions given as columns of `dirs`.

Returns a NamedTuple with fields:
- `w1`: vector of per-slice Wasserstein-1 distances
- `ks`: vector of per-slice KS statistics
- `quantile_dev`: matrix of size (length(quantiles) x S) with
  `quantile(model_slice, q) - quantile(truth_slice, q)` for each quantile level
- `dirs`: the directions used
"""
function slice_panel(
    X::AbstractMatrix,
    Y::AbstractMatrix,
    dirs::AbstractMatrix;
    quantiles = [0.01, 0.1, 0.5, 0.9, 0.99],
)
    S = size(dirs, 2)
    qs = Float64.(collect(quantiles))
    w1 = Vector{Float64}(undef, S)
    ks = Vector{Float64}(undef, S)
    qdev = Matrix{Float64}(undef, length(qs), S)
    @inbounds for j in 1:S
        dir = view(dirs, :, j)
        u = Vector{Float64}(undef, size(X, 2))
        v = Vector{Float64}(undef, size(Y, 2))
        for i in eachindex(u)
            u[i] = dot(dir, view(X, :, i))
        end
        for i in eachindex(v)
            v[i] = dot(dir, view(Y, :, i))
        end
        w1[j] = wasserstein1(u, v)
        ks[j] = ks_statistic(u, v)
        # quantile deviations: model minus truth
        qu = _empirical_quantiles_sorted(sort(u), qs)
        qv = _empirical_quantiles_sorted(sort(v), qs)
        for k in eachindex(qs)
            qdev[k, j] = qu[k] - qv[k]
        end
    end
    return (w1 = w1, ks = ks, quantile_dev = qdev, dirs = dirs)
end

# Compute KS statistic from a label sequence over sorted pooled values.
# labels[i] is true if the i-th value in the sorted pooled vector belongs to
# sample u (size n), false if it belongs to sample v (size m).
# tie_next[i] is the index of the last element in the tie group starting/containing i
# (i.e. scan should update dmax at tie group boundaries). We pass precomputed
# group boundaries as an index vector of group-end positions.
function _ks_from_labels(labels::AbstractVector{Bool}, n::Int, m::Int, group_ends::AbstractVector{Int})
    cu = 0
    cv = 0
    dmax = 0.0
    @inbounds for g in eachindex(group_ends)
        e = group_ends[g]
        s = g == 1 ? 1 : (group_ends[g - 1] + 1)
        for i in s:e
            if labels[i]
                cu += 1
            else
                cv += 1
            end
        end
        d = abs(cu / n - cv / m)
        if d > dmax
            dmax = d
        end
    end
    return dmax
end

# Build group-end indices for a sorted vector (positions where value changes).
function _tie_group_ends(sorted_z::AbstractVector{Float64})
    N = length(sorted_z)
    ends = Int[]
    N == 0 && return ends
    @inbounds for i in 2:N
        if sorted_z[i] != sorted_z[i - 1]
            push!(ends, i - 1)
        end
    end
    push!(ends, N)
    return ends
end

"""
    ks_permutation_test(u, v; n_perm = 1000, rng = Random.default_rng())

Two-sample Kolmogorov-Smirnov permutation test. Returns `(D, p)` where `D` is
the observed KS statistic and `p` is the permutation p-value computed as
`(1 + count(D_perm >= D_obs)) / (1 + n_perm)`.

The permutation null is generated efficiently by pooling and sorting the values
once, then shuffling the label sequence and scanning in O(N) per permutation.
"""
function ks_permutation_test(u::AbstractArray, v::AbstractArray; n_perm::Int = 1000, rng = default_rng())
    su = Float64.(vec(collect(u)))
    sv = Float64.(vec(collect(v)))
    n = length(su)
    m = length(sv)
    if n == 0 || m == 0
        return (NaN, NaN)
    end
    N = n + m
    z = Vector{Float64}(undef, N)
    labels = Vector{Bool}(undef, N)
    @inbounds for i in 1:n
        z[i] = su[i]
        labels[i] = true
    end
    @inbounds for j in 1:m
        z[n + j] = sv[j]
        labels[n + j] = false
    end
    # sort pooled values, carrying labels
    ord = sortperm(z)
    zsorted = z[ord]
    lsorted = labels[ord]
    group_ends = _tie_group_ends(zsorted)

    D_obs = _ks_from_labels(lsorted, n, m, group_ends)
    count_ge = 0
    # work on a copy for shuffling
    lperm = copy(lsorted)
    @inbounds for _ in 1:n_perm
        shuffle!(rng, lperm)
        Dp = _ks_from_labels(lperm, n, m, group_ends)
        if Dp >= D_obs
            count_ge += 1
        end
    end
    p = (1 + count_ge) / (1 + n_perm)
    return (D = D_obs, p = p)
end

"""
    sliced_ks_test(X, Y, dirs; n_perm = 1000, rng = Random.default_rng())

Per-slice two-sample KS permutation tests for `X` (model, d-by-n) and `Y`
(truth, d-by-m) along the directions given as columns of `dirs`.

Returns a NamedTuple with fields:
- `ks`: vector of observed per-slice KS statistics
- `p`: vector of per-slice permutation p-values
- `p_min_bonferroni`: `min(p) * S` clamped to 1
- `p_median`: median of the per-slice p-values
"""
function sliced_ks_test(
    X::AbstractMatrix,
    Y::AbstractMatrix,
    dirs::AbstractMatrix;
    n_perm::Int = 1000,
    rng = default_rng(),
)
    S = size(dirs, 2)
    ksvals = Vector{Float64}(undef, S)
    pvals = Vector{Float64}(undef, S)
    @inbounds for j in 1:S
        dir = view(dirs, :, j)
        u = Vector{Float64}(undef, size(X, 2))
        v = Vector{Float64}(undef, size(Y, 2))
        for i in eachindex(u)
            u[i] = dot(dir, view(X, :, i))
        end
        for i in eachindex(v)
            v[i] = dot(dir, view(Y, :, i))
        end
        res = ks_permutation_test(u, v; n_perm = n_perm, rng = rng)
        ksvals[j] = res.D
        pvals[j] = res.p
    end
    pminb = min(minimum(pvals) * S, 1.0)
    return (ks = ksvals, p = pvals, p_min_bonferroni = pminb, p_median = median(pvals))
end

"""
    rank_histogram(X, Y, dirs; bins = 10)

Compute the PIT / ensemble rank histogram for each projection direction.

For each slice, every truth value is ranked within the model sample using the
mid-rank (number of model values strictly less plus half the ties). Ranks are
scaled to (0,1) by dividing by the model sample size and histogrammed into
`bins` equal bins over [0,1]. A flat histogram indicates a calibrated model.

Returns a `bins`-by-`S` matrix of integer counts.
"""
function rank_histogram(
    X::AbstractMatrix,
    Y::AbstractMatrix,
    dirs::AbstractMatrix;
    bins::Int = 10,
)
    S = size(dirs, 2)
    H = zeros(Int, bins, S)
    n_model = size(X, 2)
    @inbounds for j in 1:S
        dir = view(dirs, :, j)
        u = Vector{Float64}(undef, n_model)
        for i in 1:n_model
            u[i] = dot(dir, view(X, :, i))
        end
        sort!(u)
        for k in 1:size(Y, 2)
            yv = dot(dir, view(Y, :, k))
            # count model values strictly less and equal (for mid-rank)
            # use searchsorted on sorted model sample
            lo = searchsortedfirst(u, yv)  # first index >= yv
            hi = searchsortedlast(u, yv)   # last index <= yv
            less = lo - 1
            eq = hi - lo + 1
            rank = less + 0.5 * eq
            # scale to (0,1)
            r = n_model == 0 ? 0.5 : rank / n_model
            # map to bin index in 1:bins
            b = clamp(ceil(Int, r * bins), 1, bins)
            # handle r == 0 case (goes to bin 1)
            if r <= 0.0
                b = 1
            end
            H[b, j] += 1
        end
    end
    return H
end

# Central moment of order p for a vector.
function _central_moment(v::AbstractVector{Float64}, p::Int)
    n = length(v)
    n == 0 && return NaN
    mu = mean(v)
    s = 0.0
    @inbounds for i in 1:n
        s += (v[i] - mu)^p
    end
    return s / n
end

# Skewness of a 1D sample using moment ratio m3 / m2^1.5.
function _skewness1(v::AbstractVector{Float64})
    m2 = _central_moment(v, 2)
    m3 = _central_moment(v, 3)
    if m2 <= 0.0
        return 0.0
    end
    return m3 / (m2^1.5)
end

# Excess kurtosis of a 1D sample using moment ratio m4 / m2^2 - 3.
function _kurtosis1(v::AbstractVector{Float64})
    m2 = _central_moment(v, 2)
    m4 = _central_moment(v, 4)
    if m2 <= 0.0
        return 0.0
    end
    return m4 / (m2 * m2) - 3.0
end

# Convert covariance matrix to correlation matrix. Returns identity-like behavior
# for zero-variance dimensions.
function _correlation_matrix(C::AbstractMatrix{Float64})
    d = size(C, 1)
    R = Matrix{Float64}(undef, d, d)
    s = Vector{Float64}(undef, d)
    @inbounds for i in 1:d
        s[i] = sqrt(max(C[i, i], 0.0))
    end
    @inbounds for i in 1:d
        for j in 1:d
            if s[i] > 0.0 && s[j] > 0.0
                R[i, j] = C[i, j] / (s[i] * s[j])
            else
                R[i, j] = i == j ? 1.0 : 0.0
            end
        end
    end
    return R
end

"""
    moment_diagnostics(X, Y)

Basic moment-based comparison between model samples `X` (d-by-n) and truth
samples `Y` (d-by-m).

Returns a NamedTuple with fields:
- `mean_shift`: Mahalanobis norm of the mean difference with respect to the
  truth covariance, sqrt((mux-muy)' * cov(Y)^{-1} * (mux-muy))
- `cov_rel_error`: ||cov(X)-cov(Y)||_F / ||cov(Y)||_F
- `corr_max_diff`: maximum absolute difference between correlation matrices
- `skew_gap`: maximum over coordinates of |skewness(X_i) - skewness(Y_i)|
- `kurtosis_gap`: maximum over coordinates of |excess_kurtosis(X_i) - excess_kurtosis(Y_i)|
"""
function moment_diagnostics(X::AbstractMatrix, Y::AbstractMatrix)
    Xf = Matrix{Float64}(X)
    Yf = Matrix{Float64}(Y)
    d = size(Xf, 1)

    mux = vec(mean(Xf, dims = 2))
    muy = vec(mean(Yf, dims = 2))
    Cx = cov(Xf; dims = 2)
    Cy = cov(Yf; dims = 2)

    dm = mux - muy
    # Mahalanobis norm of mean difference w.r.t. truth covariance
    mean_shift = NaN
    try
        F = cholesky(Symmetric(Cy))
        v = F \ dm
        mean_shift = sqrt(max(dot(dm, v), 0.0))
    catch
        # fall back to pinv-based solve
        v = pinv(Matrix(Symmetric(Cy))) * dm
        mean_shift = sqrt(max(dot(dm, v), 0.0))
    end

    denom = norm(Cy)
    cov_rel_error = denom == 0.0 ? (norm(Cx - Cy) == 0.0 ? 0.0 : Inf) : norm(Cx - Cy) / denom

    Rx = _correlation_matrix(Matrix(Cx))
    Ry = _correlation_matrix(Matrix(Cy))
    corr_max_diff = maximum(abs.(Rx - Ry))

    skew_gap = 0.0
    kurt_gap = 0.0
    @inbounds for i in 1:d
        sx = _skewness1(vec(Xf[i, :]))
        sy = _skewness1(vec(Yf[i, :]))
        kx = _kurtosis1(vec(Xf[i, :]))
        ky = _kurtosis1(vec(Yf[i, :]))
        ds = abs(sx - sy)
        dk = abs(kx - ky)
        if ds > skew_gap
            skew_gap = ds
        end
        if dk > kurt_gap
            kurt_gap = dk
        end
    end

    return (
        mean_shift = mean_shift,
        cov_rel_error = cov_rel_error,
        corr_max_diff = corr_max_diff,
        skew_gap = skew_gap,
        kurtosis_gap = kurt_gap,
    )
end

"""
    compare_samples(X, Y; dirs = nothing, S = 64, n_perm = 500, bins = 10,
                    rng = Random.default_rng(), quantiles = [0.01,0.1,0.5,0.9,0.99])

Run the full set of sliced and moment diagnostics comparing model samples `X`
(d-by-n) and truth samples `Y` (d-by-m).

If `dirs` (d-by-S matrix) is not given, `S` random directions are generated
with `rng`. For paired comparisons of several models against the same truth,
pass the same `dirs` (and subsample the truth identically) so the per-slice
statistics are comparable across models.

Returns a NamedTuple with fields:
- `sliced_w1`: mean sliced Wasserstein-1 distance
- `panel`: result of `slice_panel`
- `ks`: result of `sliced_ks_test`
- `rank_hist`: rank histogram matrix from `rank_histogram`
- `moments`: result of `moment_diagnostics`
"""
function compare_samples(
    X::AbstractMatrix,
    Y::AbstractMatrix;
    dirs = nothing,
    S::Int = 64,
    n_perm::Int = 500,
    bins::Int = 10,
    rng = default_rng(),
    quantiles = [0.01, 0.1, 0.5, 0.9, 0.99],
)
    d = size(X, 1)
    if dirs === nothing
        dirs = slice_directions(d, S; rng = rng)
    end
    panel = slice_panel(X, Y, dirs; quantiles = quantiles)
    sw1 = mean(panel.w1)
    ks = sliced_ks_test(X, Y, dirs; n_perm = n_perm, rng = rng)
    rh = rank_histogram(X, Y, dirs; bins = bins)
    moms = moment_diagnostics(X, Y)
    return (sliced_w1 = sw1, panel = panel, ks = ks, rank_hist = rh, moments = moms)
end
