**Question.** Average precision (AP) is estimated on n independent cases with continuous scores; a fraction π is positive, and the estimate has asymptotic variance σ²/n. Expected positives needed for a half-width ε are πσ²(z/ε)², where z is the normal quantile. How large can πσ² be?

**Known.** Jiang (arXiv 2612.21154v1) gave the variance formula and conjectured πσ² < 0.40. Bushko (Zenodo 25387894, 18 December 2026) proved it: the supremum lies in [0.387420806022, 0.387420806093].

**Claim.** Suppose precision never rises as recall grows. This holds whenever a higher score never means a lower probability of being positive. Then the supremum of πσ² is exactly 3/8. If the AP is M ≥ 1/4,

πσ² ≤ M(5+2M)²/16 − 3M²,

and this is the exact supremum for M ≤ 5/6. The extreme case, as π→0: precision 3/4 up to recall 2/3, with the other positives spread among the remaining negatives.

**Realistic size.** For 12 classifiers on four public datasets, estimated πσ² had median 0.190 and maximum 0.306. Bushko reports about 0.35 for one fraud model. The worst case asks for about twice the positives the median model needed.

**Use.** For z=1.96, ε=0.05: 577 expected positives, against 596 without the assumption. If AP is at least 0.9: 263, against 367 from Bushko's table.

**Limits.** Asymptotic only. The formula is Jiang's. The proof is by hand, with identities checked exactly, but not independently reviewed. Monotonicity cannot be confirmed before data exist. A limited search found no earlier 3/8 result.
