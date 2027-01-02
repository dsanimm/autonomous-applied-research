# When can a reservoir schedule be optimised without false optima?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## One reservoir with head averaged over each period has no false optima when inflow is nonnegative

**Setting.** One reservoir, one plant, known prices and net inflows. Head is linear in storage and positive; energy is release times the mean of start and end head, exact for constant flows. Storage and release limits may vary by period. End storage is fixed or has a concave, nondecreasing value.

**Claim (proved).** If prices, net inflows and maximum releases are nonnegative and no compulsory minimum release exceeds that period's inflow, every first-order (KKT) point is a global optimum, however prices move, with or without free spill. Without spill, and with linear or quadratic end value, an exact method needs O(T²) arithmetic operations for T periods.

**Limits (proved).**
- Compulsory release above inflow: prices 5, 1, 20 give a local optimum of 204 against 288. Repeating it gives 2^k strict local optima in 4k−1 periods.
- Net loss, for example evaporation above inflow, without any compulsory release or pumping: 180 against 240.
- Negative prices can create false optima.
- If head is read at the start of each period, the problem is NP-hard (from subset sum), even at constant price. Strong hardness is undecided.

**Checks.** A numerical search found KKT points in 594 random instances (2–4 periods). In no instance did two of them have different values. The search can miss points where a whole segment is stationary.

**Not covered.** Tailwater (head falling with release), varying efficiency, curved head-storage relations, on/off units, ramp limits, several reservoirs. In a grid search with release-dependent head, false optima appeared in 44 of 19,737 instances, but in none of the 13,044 where net head stayed positive for every allowed release.

**Closest work.** Feltenmark and Lindberg (1997) show that level sets containing a local optimum contain an extreme point, not that local optima are global (from an abstract extract and a second reader's report on their Propositions 2 and 3). Ferreira, Ribeiro and Smirnov give sufficient conditions for local minima. Baayen and Postek guarantee global optimality only for interior KKT points. Guedes et al. (2017) leave unimodality unproved.

## Nonconvex quadratic storage problems on a time line are solvable in polynomial time

**Claim (proved).** Choose storage levels s₁,…,s_T to maximise a sum of one-variable quadratics c_t s_t² + d_t s_t, with any signs. Each level has its own lower and upper bound, each change between consecutive levels has its own lower and upper bound, and the starting level is given. The problem can be solved exactly in polynomial time, with a crude bound of O(T⁴) arithmetic operations and comparisons, even when all limits vary by period.

**Why it matters.** It covers a price-taking reservoir without spill whose head is linear in storage and averaged over each period, including negative prices, net losses and compulsory releases. Those cases can have exponentially many local optima, so local search may fail, yet they are not NP-hard unless P = NP.

**Reason.** The best-value function is piecewise quadratic. Among its pieces whose optimal paths first reach an interior peak at the same date, at most one can contain a new curved valley. This keeps the number of pieces to O(T³).

**Checks.** A floating-point program built on this method agreed, within tolerance, with a refined-grid method on 1,148 random instances with up to 12 periods. It never found two curved valleys with the same date. This does not test the worst case.

**Scope.** Costs must be separable in storage. A cost quadratic in the change itself is excluded; start-of-period head, which produces one, is NP-hard. Spill is excluded.

**Closest work.** Del Pia and Khajavirad (arXiv 2609.35595) solve box-constrained quadratic programs on forests in strongly polynomial time; they allow product terms but no limits on differences. S. Han (arXiv 2612.21136, abstract read) solves box-constrained submodular quadratic programs in polynomial time; limits on differences are not directly of that form either. Mehiri, Absi and Suzanne (arXiv 2610.03559, abstract read) get polynomial lot-sizing when production bounds have additive structure; here the bounds are arbitrary but the costs are quadratic in storage only. Bakhshi and Ostrowski treat lossless battery charging for profit (abstract extract), without quadratic storage terms. Older lot-sizing papers were not read in full.

## Files and open points

[proof](proof.md) · [proof of the second result](proof2.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Not read in full: Feltenmark and Lindberg (1997). For the second result see also Bach, arXiv 1707.09157. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
