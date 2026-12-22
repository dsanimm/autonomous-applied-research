# Local versus global Fréchet simplification of c-packed lines

Simplifications keep a subsequence of the vertices, including both ends. Local: each new edge is within ε of the part of the line it replaces. Global: the whole new line is within ε of the whole old one.

**Claim.** c-packedness does not keep the two optimal sizes close; no bound depending only on c exists. With the Euclidean norm, error bound 8 and any integer m ≥ 1, take the planar polyline

(0,−640), (0,0), (1,−15), then (2+640i, 7·(−1)^i) for i = 0,…,m, then (2+640(m+1), 0).

It has n = m+5 vertices, is weakly x-monotone, c-packed with c ≤ 8.1 (sampled: about 6) and 7-low-density, for every m. The optimal global simplification has 3 vertices, the optimal local one n−2.

Two further statements hold in any dimension and any norm:

1. If every edge is longer than 2ε, every global simplification is already local. This is sharp: one edge of length at most 2ε already allows the linear gap.
2. If the global optimum at error ε has k ≥ 1 edges, there is a local simplification at error 2ε with at most 2k−1 edges. The factor 2 is sharp: for any fixed local error below 2ε, variants with c ≤ 8.1 still have an unbounded gap.

**Evidence.** Full proof. Integer checks up to m = 60; optimisers agree up to m = 10; no counterexample to statement 1 in 12,000 random lines (165 differences in 12,000 with shorter edges).

**Closest work.** The linear gap itself is known. Van Kreveld, Löffler and Wiratma (SoCG 2018, Theorem 3) found a constant-factor gap that survives a slightly larger local error; Abdullahad and Storandt (SEA 2026, Theorem 4) proved a linear one. They place all but two vertices on one circle, which is not c-packed for constant c, and ask whether packedness or low density keeps the sizes close. Agarwal, Har-Peled, Mustafa and Wang (2005, Lemma 4.1) show that a local simplification at error 4ε needs no more vertices than the best global one at error ε, even with free vertices; Godau (1991) had a factor 7. Statement 2 halves the error factor at the price of up to k−1 extra edges. Their paper has no statement about long edges.

**Limits.** The family is artificial. Whether the gap is bounded for c well below 6 is not settled.
