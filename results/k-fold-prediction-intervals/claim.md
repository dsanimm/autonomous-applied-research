**Claim.** Take i.i.d. data, K ≥ 3 equal folds of size m, any score and any deterministic fitting algorithm that ignores the order of its training points (independent random seeds per fold, or one shared seed, are also covered). Let W(m) be the worst miscoverage of K-fold CV+ or cross-conformal prediction at level 0 < α < 1/2, over all distributions and such algorithms. Then

limsup W(m) as m → ∞ ≤ (2 − 1/(18K²))·α.

So for every fixed K the limit is strictly below 2α. For K = 3 and 5 the factor is at most 1.8747 and 1.9742.

**Question settled.** Athikam, David, Avula and Lim (Zenodo 23789627, October 2026, Section 6) state that "whether the limit is strictly below 2α for every fixed K ≥ 3 is open". It is strictly below. The exact limit is unknown; their lower bounds for α ≤ 1/3 are 1.427α (K = 3) and 1.519α (K = 5).

**Evidence.** A short hand proof gives the general bound; integer-checked finite certificates give the two constants.

**Closest prior work.** Barber et al. (2021) prove about 2α. Athikam et al. prove 3α/2 for K = 2, and factor 2 as K → ∞.

**What changes.** Users of CV+ with a fixed number of folds have a large-sample guarantee slightly better than 1 − 2α.

**Limits.** The gain is tiny for many folds (factor 1.99945 at K = 10). At α = 0.1 the explicit finite-sample bound drops below 2α only beyond about 114,000 points per fold (K = 3). Non-i.i.d. data and unequal folds are not covered.
