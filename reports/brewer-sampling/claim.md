# Brewer's sampling method is not negatively associated in general

**Claim.** Fix sample size n and population size N > n, with inclusion probabilities strictly between 0 and 1 that sum to n. Brewer's draw-by-draw method is negatively associated for every such vector if and only if n ≤ 2 or N = n+1. For every other case (3 ≤ n ≤ N−2) some vector makes two units positively correlated.

**Smallest example.** n=3, N=5, probabilities (0.99, 0.99, 0.34, 0.34, 0.34). The first two units have covariance exactly 70282971/633506290000 ≈ 1.11×10⁻⁴.

**How extreme must it be?** Take two units with probability a, the rest shared equally among very many tiny units. For fixed a above (below) the unique interior root a*=0.715331862959…, covariance is positive (negative) for sufficiently large n and then sufficiently many tiny units. For example 0.71531 is below the root. For n=3 in this family the threshold is about 0.909 (numerical).

**Limits.** Positive covariance defeats a termwise argument for a nonnegative Sen–Yates–Grundy variance estimate. It does not show that the estimate is negative. The script checks the small example exactly and samples larger cases.

**Closest work.** Chauvet and Gerber (arXiv 2006.16600v2) call this question open and prove an exponential inequality for Brewer's method without negative association; that inequality is unaffected. Their 2026 journal introduction explicitly leaves NA open, and Section 4 proves the exponential bound separately. Brewer's own papers were not opened; the proof uses the known result that his method has the exact inclusion probabilities. Brändén and Jonasson (2012), on negative dependence in sampling, was not opened either and may cover part of n ≤ 2. The n ≤ 2 part relies on the theorem of Borcea, Brändén and Liggett that strongly Rayleigh measures are negatively associated.
