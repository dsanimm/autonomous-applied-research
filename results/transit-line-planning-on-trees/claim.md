**Setting.** Line planning on all lines (LPAL): choose simple paths ("lines") and positive integer frequencies in a transit network so that each edge's total frequency lies between a given lower bound and a given upper bound (0 ≤ lower ≤ upper), at minimum cost. Costs are nonnegative rationals: per edge covered, per run of a line, optionally a fixed cost per distinct line. Numbers are binary.

**Claims.**
1. On trees without the fixed cost per distinct line, an optimal plan can be computed in time polynomial in the input length, even when frequency bounds are exponentially large.
2. The decision version is in NP on every graph, with or without that fixed cost: some optimal plan uses fewer than 2m·log₂(4m) distinct lines (m ≥ 1 edges). This part is a consequence of a known theorem (below) that seems not to have been noted for LPAL; the proof given is elementary.

**Evidence.** Full proofs. For claim 1, joining line ends at stations becomes a capacitated b-matching. Code matched an integer program over all paths on 540 random trees (at most 8 edges).

**Closest prior work.** Heinrich, Schiewe and Seebach (ATMOS 2022) gave an algorithm for trees polynomial in the frequency bound b (cost in O(n·b³), a plan in O(n³·b³)), and a polynomial one when lower and upper bounds coincide. They listed both questions as open; their 2023 paper still calls membership in NP unknown. Bussieck (1998) used b-matching for star networks. For claim 2, Aliev, De Loera, Eisenbrand, Oertel and Weismantel (arXiv 1712.08923, Theorem 1) bound the support of optimal integer solutions; with the loads and the lines of an optimal plan fixed, their theorem gives even m·log₂(4m) lines. A limited search found no earlier answer to claim 1.

**Limits.** Claim 1 needs all paths to be allowed: with a prescribed list of lines, trees are already NP-hard (Torres et al., Line Planning on Tree Networks, 2008). With the fixed cost, paths and stars are NP-hard. No practical speed is claimed.
