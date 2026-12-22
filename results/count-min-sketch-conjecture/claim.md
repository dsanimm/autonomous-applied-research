**Claim.** Conjecture 4.1 of Ben Mazziane and Marfoq, "Count-Min Sketch with Conservative Updates: Worst-Case Analysis" (arXiv:2405.12034v2) is false. It says: "Under Assumption 2.1, for any item i and stream r, the following inequality holds: E[e_i(t, r)] ≤ E[e*(t)]", where e*(t) is the error of an absent item after t pairwise distinct items, m counters are shared, and each item gets a uniform d-subset.

**Exact counterexamples (absent item i)**
- m=9, d=7, stream `abcdab`: 68863/31104 ≈ 2.2140 versus 2.2111.
- d=m−1, every m≥12: `aabcddeeaabc`.
- d=m−2, every m≥10: `abcdabcd…` exceeds the all-distinct stream by an amount growing linearly in t. At m=20 the error per step tends to 0.4756, versus at most 0.4562 (4.3% more). The same holds for each fixed m−d≥2 once m is large.

So all-distinct streams, which that paper analyses as the worst case, do not bound the expected error of every stream.

**Scope.** The proofs need d close to m, which is unusual in practice. Simulation with fresh seeds and separate code finds smaller excesses at lower d/m for round-robin over k items: (m,d,k)=(20,10,24) +0.5%, (40,10,64) +0.8%, (30,6,80) +0.4%, each above 8 standard errors. Other k give less error than distinct items. I found no violation in coarse tests at d/m≤0.15. The conjecture may hold for small d/m.

**Prior work.** The paper proves only that, within one stream, absent items have the largest expected error (Proposition 4.1). That remains true. I found no earlier refutation.
