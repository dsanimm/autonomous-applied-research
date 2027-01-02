# When does blind retrial block less than joining the least loaded?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## When blind retrial blocks less than least-loaded-of-d at every load

**Model.** Identical servers with C≥2 places, Poisson arrivals, exponential service. "Retrial-of-D" tries up to D random servers and takes the first that is not full. "Least-loaded-of-d" joins the emptiest of d. Blocking is compared at the mean-field (infinitely many servers) fixed points.

**Claim (proved).** For integers d≥2, D≥1 let A=(d+d²+...+d^C)/C.
- D ≥ A: retrial blocks strictly less at every load.
- D ≤ d: retrial blocks strictly more at every load.
- d<D<A: retrial blocks more at all sufficiently light loads and less at all sufficiently heavy loads.

So retrial wins at every load exactly when CD ≥ d+...+d^C. The same criterion holds for the fixed points whenever a server's total completion rate does not fall as it fills, such as a single-server queue with C places.

**Limits.**
- The required D grows quickly: for d=2 it is 3, 5, 13 and 205 at C=2, 3, 5 and 10.
- Just below A the reversal is practically invisible: for C=4, d=2, D=7 it was computed only where blocking is below 1e-68; for C=3, d=2, D=3, below 32% load, with blocking under 0.0003.
- The light-load reversal needs many servers. With a fixed number N≥D and distinct samples, any D > d wins as load tends to zero (proved).
- A single crossing in the middle case is not proved; computed loss-model cases showed at most one.

**Evidence.** Full proof, consistent with 1,196 high-precision comparisons (C=2–4, d=2–3).

**Closest work.** Cuesta, Jonckheere, Prabhu and Brun, arXiv 2611.06267 (loss model only), prove the heavy-load statement for D > d, a non-strict ordering for D = d, and every-load dominance only for C=2, d=2, D ≥ 3. They give no general criterion and say that for other parameters dominance "fails at small" load. That is too broad: C=3, d=2, D=5 is a counterexample.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Part of the comparison overlaps arXiv 2611.06267, which is credited above. The proof and checks were read only by sessions of one AI model family.
