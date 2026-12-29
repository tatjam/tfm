# J2 numerical experiment: local UT error and covariance feedback

Generated with `code/figures/UTFeedback.jl` using the repository's MEE J2
propagator. This is a numerical check of the argument in `notes/ut.typ`, not a
proof of a general error bound.

## Setup

- 4,000 Monte Carlo samples, integrated continuously with checkpoint output.
- Near-circular LEO, with the moderate correlated RTN uncertainty from
  `code/figures/Cases.jl`, mapped to MEE by its Jacobian. Initial standard
  deviations include nominal $\sigma_p\approx137.5$ m and
  $\sigma_L\approx5.02\times10^{-5}$ rad. All methods are initialized from
  the actual sample moments ($\sigma_p\approx136.5$ m and
  $\sigma_L\approx5.10\times10^{-5}$ rad for the principal seed).
- `Tsit5`, `reltol=abstol=1e-10`.
- Sequential methods resample four or eight times per nominal orbit. Oracle
  methods restart from the true Monte Carlo mean and covariance at every
  step, isolating one-step transform error.
- Main runs use $\alpha=1$, $\kappa=-3$, $\beta=0$. Thus, for the classical
  methods, $P_{\rm UT}=M-cc^T$ and $P_{\rm MUT}=M=P_{\rm UT}+cc^T$.
- `CL_MUT` is the repository's corrected-linear variant, which keeps the mean
  correction out of the linearization state. Its covariance formula is the
  same as classical MUT in this parameter regime; it is not an independent
  covariance correction, but checks the effect of the altered mean path.
- Errors are scaled Frobenius covariance errors: row/column $i$ is divided by
  the Monte Carlo standard deviation of coordinate $i$ at the same epoch.

Reproduce the principal run from the repository root:

```sh
julia --project=code -t12 code/figures/UTFeedback.jl
notes/ut/.venv/bin/python notes/ut/plot_j2_feedback.py \
  notes/ut/j2_feedback_100_orbits.csv
```

Environment variables documented at the top of the Julia file control the
sample count, horizon, uncertainty scale, sigma-point parameters and force
model.

## Final-step results

| Case | Sequential UT | Sequential MUT | Sequential CL-MUT | One-step oracle UT | One-step oracle MUT |
|---|---:|---:|---:|---:|---:|
| J2, 6 orbits | 0.0000115 | 0.0000115 | 0.0000115 | 0.00000457 | 0.00000458 |
| J2, 6 orbits, 20x initial std. dev. | 0.000156 | 0.000211 | 0.000244 | 0.0000990 | 0.000107 |
| J2, 50 orbits | 0.00191 | 0.00305 | 0.00304 | 0.000124 | 0.000144 |
| J2, 50 orbits, independent seed | 0.00193 | 0.00315 | 0.00314 | 0.000277 | 0.000256 |
| J2, 100 orbits | **0.0592** | **0.0920** | **0.0920** | **0.000957** | **0.00185** |
| Two-body control, 100 orbits | 0.000013 | 0.000013 | 0.000013 | 0.000004 | 0.000004 |

The two-body control is important: the large long-horizon effect in this test
requires the J2 coupling, rather than being produced by Keplerian phase shear
alone.

At 100 orbits, sequential UT's final error is about 62 times its one-step
oracle error. This supports the existence of accumulated covariance feedback.
It does **not** support the claim that classical MUT or CL-MUT fixes it: both
are worse in this run. At the final epoch, for example,

- Monte Carlo: $\sigma_p=234.3$ m, $\sigma_L=0.018718$ rad;
- UT: $\sigma_p=243.9$ m, $\sigma_L=0.018770$ rad;
- MUT: $\sigma_p=249.2$ m, $\sigma_L=0.018794$ rad.

The very large normalized spikes visible around 63.75 and 86.75 orbits occur
when the Monte Carlo $p$-variance nearly collapses at refocusing epochs. They
should not be interpreted as a correspondingly large physical covariance
explosion.

For comparison, the library-style parameter regime $\alpha=10^{-3}$,
$\kappa=0$, $\beta=2$ gave only small six-orbit errors (sequential UT
$2.92\times10^{-5}$, MUT $1.17\times10^{-5}$). That regime has a different
rank-one covariance identity and should not be conflated with the
single-weight derivation in the notes.

## Files

- `j2_feedback_100_orbits.csv` and `.svg`: principal J2 experiment.
- `j2_feedback_100_orbits_kepler.csv`: two-body control.
- `j2_feedback_50_orbits.csv` and `j2_feedback_50_orbits_seed2.csv`: seed check.
- `j2_feedback.csv`, `j2_feedback_stress.csv`: short-horizon and stress tests.
- `j2_feedback_small_alpha.csv`: alternative sigma-point scaling.

![J2 covariance feedback](j2_feedback_100_orbits.svg)
