# When is the locking threshold of a yarn exact?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Claim.** Warren, Ball and Goldstein (PRL 120, 158001, 2018) model a yarn as finite fibres passing tension at contacts capped by Coulomb friction. They guess the best transfer pattern, get a locking threshold N·mu = C* (N contacts per fibre, mu mean friction), and speculate that it is exact for long fibres. Here C* = 8x0² = 6.83226…, where x0 = 0.92414… solves 2x0F(x0) = 1 and F is Dawson's integral.

1. In their continuum equation the guess is optimal: some pattern carries tension exactly when N·mu ≥ C*.
2. Random contact model: m rows (m even) of r fibres end to end, independent uniform row offsets, partners reshuffled in every column, independent friction of at most Z times its mean (Z fixed). Let mu* be the smallest mean friction that lets the yarn carry tension. N·mu* converges in probability to C* when m and N grow, log(mN)/min(m,N) → 0 and r stays bounded. Scatter enters the limit only through its mean.
3. Long fibres alone do not suffice. At fixed m, P(N·mu* ≥ K) ≥ (mZK)^-(m-1) for every N and K ≥ 1/(mZ), so the threshold converges to no finite constant. This refutes the literal statement. The bound is tiny for many rows (2e-43 at m=20, K=7.3, Z=1.2), but it is only a lower bound and does not show that large thresholds are rare.

**Evidence.** Proofs by duality. Free-pattern programs extrapolate to 6.832. Random instances (friction spread ±20%, r=1, m=N=20, 40, 80) average 7.63, 6.98, 6.98 (four samples at 80). These are averages of the samples drawn, not estimates of a mean over all yarns. That mean is infinite at every finite size, because with probability at least N^-(m-1) all fibre ends line up and no friction can lock the yarn. The published case gives 7.31 ± 0.12 (published: 7.3 ± 0.2).

**Limits.** Convergence is slow. Strong scatter raises the threshold at finite length: with three quarters of contacts frictionless, the rest at four times the mean, m=20, r=1, N=50, it averages 14 to 16, against 7.0 for ±20% scatter. Tighter solver tolerances raised this average, and its error has no certified bound. A registered prediction that row offsets alone fix thresholds failed. Unshuffled yarns are not covered.

**Closest work.** The 2018 paper (arXiv 1804.07606) already has the constant C*, the tension profile written with Dawson's integral, the guessed pattern, the conjecture that it is exact, and numerics. It has no proof. New, as far as the searches show: the proof that the guess is optimal, the limit for random contacts, and the failure at fixed m. Seguin and Crassous (PRL 128, 078002, 2022, arXiv 2110.04206) study how twist amplifies friction in yarn, a different question; only the abstract was read.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Works citing the 2018 paper were checked by title only. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
