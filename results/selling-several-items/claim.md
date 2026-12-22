# When to sell one item at its lowest value and optimise over the rest

**Setting.** One additive, risk-neutral buyer who may walk away; independent values, item i on [c_i, d_i] with 0 ≤ c_i < d_i and a positive, nondecreasing, continuously differentiable density f_i. Mechanisms may be random. The "last" item has lowest value a and density g; there are m ≥ 1 other items ("the rest").

**Claim (proved).**

1. Selling the last item at price a to everybody, plus an optimal mechanism for the rest, is optimal exactly when a·g(a) ≥ Λ. Here Λ depends only on the rest: it is the smallest price per unit of expected negative buyer utility at which allowing negative utility does not help the seller (∞ if there is none).
2. If c_i·f_i(c_i) < 1 for every item of the rest, Λ is finite, with an explicit upper bound. When the rest are uniform with unit widths it is (m+1+2Σ_{i<j}min(c_i,c_j)) / (1−max c_i)^(m+1).
3. "Low" lowest values cannot be dropped. For a rest of two unit-width uniform items with c1 ≥ 2, c2 = 0, Λ = ∞: the reduction is suboptimal for every last item.

**Scope.** The bound in 2 is only an upper bound. It equals Λ for a rest of one unit-width uniform item, or of two on [0,1] (Λ = 3); in general Λ is not determined. The case where some c_i·f_i(c_i) ≥ 1 is settled only partly.

**Evidence.** Full proof. Eight coarse three- and four-item linear programs are consistent with it, but such grids can miss small gains.

**Closest work.** Thirumulanathan (arXiv 2608.22371) conjectures the three-item reduction for low c1, c2 and high c3, without saying how low or high, and proves it for unit-width uniform values with c1 = c2 = 0, c3 ≥ 3; the two-item case is proved there with sufficient thresholds. Thirumulanathan, Sundaresan and Narahari (arXiv 1610.06718) have the exact two-item uniform threshold 2/(1−c1)², which the bound reproduces, and the two-item optimum from which part 3 follows by a small price change. General optimality conditions by duality are known (Daskalakis, Deckelbaum and Tzamos, 2017) but do not state such a threshold. As far as we found, new here are the exact criterion and the explicit bound for general densities and any number of items.
