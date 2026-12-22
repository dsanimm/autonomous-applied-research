**Claim.** Covariance intersection (CI) fuses estimates whose cross-correlations are completely unknown. For two estimates it is optimal; with three or more, better bounds can exist. We bound how much any better rule could gain.

Take any linear unbiased fusion of three estimates with known positive definite covariances, in any dimension, and any matrix B that dominates its error covariance for every possible correlation. Then some CI weights give a CI bound ≤ (9/8)B in the matrix order. Replacing CI can thus shrink the optimised trace by at most 1/9 (11.1%). The factor is sharp for the trace in every dimension ≥ 2.

For N ≥ 2 estimates of a two-dimensional state, the sharp factor is (N²/2)sin²(π/2N): 1, 1.125, 1.172 for N = 2, 3, 4, always below π²/8 ≈ 1.234.

**Evidence.** Proof with an elementary angle lemma. `verify.py` checks extremal examples and eight planar instances exactly, and three-state cases numerically.

**Scope.** For full-state estimates, 9/8 is approached only as some covariance becomes very elongated: in our symmetric example the ratio is 1.121 at standard-deviation ratio 10:1 and 1.056 at 2:1. Three one-dimensional sensors of equal variance reach it exactly. The result concerns covariance bounds; worst-case mean-square error can be far below CI's (2 versus 4 in one example).

**Prior work.** The upper bounds can also be derived from published mathematics that does not mention fusion. For three estimates: the semidefinite relaxation gap 9/8 on three vertices (Laurent and Poljak 1995; Galli and Letchford 2010), directly if each source measures one direction, otherwise with an extra geometric step. For the plane: an inequality on polygons in ellipses (Božin and Melentijević, September 2026). Ajgl and Straka (2018, Section 3.1) already have an example with ratio exactly 9/8. We found no paper that states a limit on what can be gained over CI, beyond the factor π/2 implied by Ben-Tal and Nemirovski's ellipsoid argument. Reinhardt et al. (2015) and Cros et al. (2025) name fusion of more than two estimates as open; we limit the gain and do not construct the optimal rule.
