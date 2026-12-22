**Claim.** One run each of two randomised systems fixes the headroom for per-item routing only up to an exact interval. Headroom means the gain of a clairvoyant one-call choice over the best fixed system, an upper limit for real routers.

Let a, d be the expected shares of items both solve and both fail, b ≤ c the shares only one solves. If runs are independent given the item (essential) and nothing else is known about items, headroom can be anything from max(0, b − √(ad)) to b.

If a shared coin decides which system wins each item, the formula reports 50 points when the truth is 0.

**Evidence.** Proof, exact arithmetic, linear programs. SWE-bench Verified: 6 of 9,045 pairs have positive plug-in bounds; an exact test (items sampled independently) certifies none (smallest p = 0.91). In the top 20 none is positive, though median apparent gain is 5.0 points.

**Remedy.** Rerun both systems only on items one alone solved; expected net fresh wins bound headroom from below (observed counts need a one-sided test), without cross-system independence. In repeated-run archives (exploratory), rerunning those 19–34% of items once certified headroom at 5% in 60% (GSM8K), 21% (MATH-500) and 81% (GPQA) of trials.

**Priority.** The 1/r ambiguity for r runs follows from Vinayak, Kong and Kakade (2019). A December 2026 preprint (Zenodo 25391007) studies the same target but gives worst-case limits and budgets, not this interval. We found the interval in no source; Sijtsma and Junker (1996) and Rosenbaum (1987) remained unopened.
