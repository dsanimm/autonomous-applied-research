# When does blind retrial block less than joining the least loaded?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## When blind retrial blocks less than least-loaded-of-d at every load

**Model.** Identical servers with C≥2 places, Poisson arrivals at a positive rate λ per server, exponential service. In the basic (loss) model a server with k jobs finishes work at rate k. "Retrial-of-D" tries up to D random servers and takes the first that is not full. "Least-loaded-of-d" joins the emptiest of d. Blocking is compared at the mean-field (infinitely many servers) fixed points.

**Claim (proved).** For integers d≥2, D≥1 let A=(d+d²+...+d^C)/C.
- D ≥ A: retrial blocks strictly less at every load.
- D ≤ d: retrial blocks strictly more at every load.
- d<D<A: retrial blocks more at all sufficiently light loads and less at all sufficiently heavy loads.

So retrial wins at every load exactly when CD ≥ d+...+d^C. The same criterion holds for the fixed points whenever a server's total completion rate is positive with one job and does not fall as it fills, such as a single-server queue with C places.

**Limits.**
- The required D grows quickly: for d=2 it is 3, 5, 13 and 205 at C=2, 3, 5 and 10.
- Just below A the reversal is practically invisible in the loss model, where load means λ/C: for C=4, d=2, D=7 it was computed only where blocking is below 1e-68; for C=3, d=2, D=3, below 32% load, with blocking under 0.0003.
- The light-load reversal needs many servers. With a fixed number N≥D and distinct samples, any D > d wins as load tends to zero (proved). If instead the load is fixed and N grows, blocking tends to its fixed-point value (proof.md, Step 6). For the loss model this convergence was already known: Cuesta et al. prove it for retrial and report it for least-loaded from Xie et al. (2015).
- A single crossing in the middle case is not proved; computed loss-model cases showed at most one.

**Evidence.** Full proof, consistent with 1,196 high-precision comparisons (C=2–4, d=2–3).

**Closest work.** Cuesta, Jonckheere, Prabhu and Brun, arXiv 2611.06267 (loss model only), prove the heavy-load statement for D > d, a non-strict ordering for D = d, and every-load dominance only for C=2, d=2, D ≥ 3. They give no general criterion and say in their introduction that for other parameters dominance "fails at small" load. That is too broad: C=3, d=2, D=5 is a counterexample. It does not contradict any of their theorems.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Part of the comparison overlaps arXiv 2611.06267, which is credited above. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
