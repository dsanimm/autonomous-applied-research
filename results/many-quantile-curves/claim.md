**Claim.** For one ordered covariate, all K nondecreasing quantile curves (weighted pinball loss, ties allowed, smallest optimal fit at each level) of N ≥ 2 observations can be computed exactly in O(N log N log²K) time, for K ≥ 2 sorted levels strictly between 0 and 1 and unit-cost exact arithmetic. They are returned as at most 30N(⌊log₂K⌋+1)² constant rectangles over levels × covariate values. Writing out a full matrix costs extra: one write per level and distinct covariate value.

**Method.** Fit the middle level, then recurse. Between two fitted curves, only observations strictly between them can change side and are kept singly. The rest enter as total weights, and stretches without such observations or steps of the two curves are merged using convex-hull edges.

**The simpler idea fails.** Skipping only coordinates where two curves agree can save nothing: on decreasing data it visits NK observations.

**Evidence.** Full proof. Exact agreement with exhaustive optimisation on 5,000 small cases. On file length versus compressed length for six held-out Python packages (pooled N=6,315), predictions written beforehand all held. Observation visits:

| K | separate fits | skipping coordinates | this method (items + observations) |
|---|---|---|---|
| 31 | 195,765 | 191,985 | 75,484 |
| 999 | 6,308,685 | 2,344,864 | 124,009 |

Compiled, smooth synthetic data, N=100,000, K=999, without writing the matrix: 0.72 s, versus 12.5 s for separate fits and 5.6 s for a threshold sweep. At K=9 there is no speed gain; at K=31, about 1.5–2×.

**Closest work.** Henzi, Mösching and Dümbgen (2022) update the fitted distribution across all thresholds, which yields every quantile curve; they presume their method remains quadratic in N. Hochbaum and Lu (2017) solve one quantile level at a time. Known parts, dynamic convex hulls (Overmars and van Leeuwen 1981) made persistent (Driscoll et al. 1989) and adapted to shifted suffixes, already give an exact near-linear structure that answers any single query (level, covariate value) in O(log²N). It does not list the rectangles. I found no published version of either, but the search was limited.
