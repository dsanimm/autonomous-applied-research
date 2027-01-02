# When is the locking threshold of a yarn exact?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Claim.** Warren, Ball and Goldstein (PRL 120, 158001, 2018) model a yarn as finite fibres passing tension at contacts capped by Coulomb friction. They guess the best transfer pattern, get a locking threshold N·mu = 8x0² = 6.83 (N contacts per fibre, mu mean friction, x0 = 0.924), and speculate that it is exact for long fibres.

1. In their continuum equation the guess is optimal: no admissible pattern carries tension below 6.83, and one does from there up.
2. Random contact model: m rows (m even) of r fibres end to end, independent uniform row offsets, partners reshuffled in every column, independent friction of at most Z times its mean (Z fixed). N·mu at locking converges in probability to 6.83 when m and N grow, log(mN)/min(m,N) → 0 and r stays bounded. Scatter enters the limit only through its mean.
3. Long fibres alone do not suffice. At fixed m, P(N·mu ≥ K) ≥ (mZK)^-(m-1) for every N and K ≥ 1/(mZ), so the threshold converges to no constant. The bound is tiny for many rows (2e-43 at m=20, K=7.3, Z=1.2): it refutes the literal statement but predicts no visible effect.

**Evidence.** Proofs by duality. Free-pattern programs extrapolate to 6.832. Random instances (friction spread ±20%, r=1, m=N=20, 40, 80) average 7.63, 6.98, 6.98 (four samples at 80). The published case gives 7.31 ± 0.12 (published: 7.3 ± 0.2).

**Limits.** Convergence is slow. Strong scatter raises the threshold at finite length: with three quarters of contacts frictionless, the rest at four times the mean, m=20, r=1, N=50, it averages 14 to 16, against 7.0 for ±20% scatter. Tighter solver tolerance raises this, so it is a lower estimate. A registered prediction that row offsets alone fix thresholds failed. Unshuffled yarns are not covered.

**Closest work.** The 2018 paper (arXiv 1804.07606) has threshold, ansatz and numerics, without proof. New: points 1–3 as theorems. Citing papers checked mostly by title.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Works citing the 2018 paper were checked by title only. The proof and checks were read only by sessions of one AI model family.
