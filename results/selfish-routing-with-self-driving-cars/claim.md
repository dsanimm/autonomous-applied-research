**Setting.** Many small human-driven and autonomous cars each take a fastest route (Wardrop equilibrium; every car on a road has the same delay). With human flow x and autonomous flow y, a road's delay is t + a(κx + y), t, a ≥ 0, where κ is the space a human-driven car needs relative to an autonomous one. The price of anarchy is the largest ratio of worst-equilibrium to minimum total delay over all finite networks and demands (taken as 1 when the minimum is 0). Let k ≥ 1.

**Claim.** It is exactly:

- **1/k ≤ κ ≤ k (either type may need more space, depending on the road):** 4/(4−k) for k ≤ 2, k for k ≥ 2.
- **1 ≤ κ ≤ k (autonomous cars never need more space):** 4(k+8+4√(5k+4))/(64−k) for k ≤ 6.4; for k ≥ 6.4, (1+2V)/(3V²) with V in (0, 1/2] solving k = (1+2V)/(V³(2+V)). It grows like k^(2/3). Values: 1.61, 1.86, 2.11 at k = 2, 3, 4.
- **κ = k on every road:** 1+k/(2√k+1).

At most three parallel roads attain each value.

**Scope.** Autonomous cars keep short gaps behind any vehicle. If they do so only behind other autonomous cars, the second and third formulas fail for k > 1 in general (at k = 4 examples reach 2.22 and 2, not 2.11 and 1.8); the first still holds.

**Evidence.** Full proof; exact-arithmetic examples; 4.3 million random roads without violation; a coarse linear program within 2% in nine cases.

**Closest prior work.** Lazar, Coogan and Pedarsani (arXiv 1809.01283) proved the upper bounds 4/(4−k) for k < 4 and 4k/3, tight at k = 1 and 2, and gave examples reaching k and 1+k/(2√k+1). Their journal version calls tightness open when autonomous cars always add capacity. Perakis (2007) proved a bound of the same two-piece form, 4/(4−c²) then c², for affine asymmetric costs, where c² measures the asymmetry of a positive semidefinite cost matrix; that condition fails here whenever κ ≠ 1, and c² is not k. The bound of Kapoor and Shin (arXiv 1407.2991) gives 4k/3 here. New: the matching examples for 1 < k < 2 and the matching upper bound for k > 2 in the first case, the whole second case including the k^(2/3) rate, and the upper bound in the third.
