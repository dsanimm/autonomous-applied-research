# A conjectured blocking formula fails for non-renewal arrivals

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## A conjectured blocking formula fails for non-renewal arrivals

**Setting.** Calls arrive at s servers with no waiting room; service is exponential. B_C is the fraction of calls lost, B_T of time all servers are busy. Time unit: one mean interarrival time. Li and Whitt (2014, Conjecture 1) conjectured that, as s grows with load/s tending to 1, B_C/B_T tends to the expected number of arrivals in an exponential time of mean 1 after an arbitrary arrival, renewal or not.

**Claim.** False.

1. Let Poisson arrivals switch between rates a > 1 > b ≥ 0 (mean 1, total switching rate r); c=(a−1)(1−b). The limit for load/s → 1 is 1+c/(1+r−z), with z the smaller root of z²−(a+b+r)z+ab=0. The conjecture gives 1+c/(1+r): correct if b = 0 (a renewal process), otherwise too small. The limit can approach any a > 1 while the conjecture approaches 1.
2. For any Markovian arrival process (D0, D1) with finitely many phases, irreducible phase process, and s/load tending to any γ > 0: let G be the minimal nonnegative solution of D1+(D0−γI)G+γG²=0, η its largest eigenvalue, g the left eigenvector with sum 1. Then B_C/B_T tends to η/(g(γI−D0−γG)⁻¹1).

**Numbers.** In the authors' test case (hyperexponential plus Poisson streams, exponential service) B_T/B_C tends to 0.841 as load/s tends to 1; the conjecture gives 0.889. Their simulations, at load/s between about 0.4 and 1, give 0.82–0.84. Exact values lie within 0.01 of these at loads 50 and 100, 0.023 at load 10 (unexplained). With three rates the conjecture can be too large (2.64 against 1.98, numerical only).

**Limits.** Fast switching makes the error negligible; slow bursts need very large s. Non-exponential service is not covered.

**Closest work.** Li and Whitt, Performance Evaluation 80 (2014), cover renewal arrivals and warn that the arrival state when servers fill "need not be" typical. They give no counterexample or correction.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Not read: Whitt and Zhao, Naval Research Logistics 64 (2017), 177–202. The second reader could open only its online appendix, which it reports describes time-varying approximations. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
