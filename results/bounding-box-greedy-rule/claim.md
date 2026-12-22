# Claim

**Question.** Abrahamsen and Halperin (*Ten Problems in Geobotics*, arXiv 2408.12657; CGT 2026) pose Problem BoundingVolumeHierarchy. Given a tetrahedralization, can a binary hierarchy that minimizes the sum of axis-parallel bounding-box volumes over all nodes be found in polynomial time? They describe a top-down rule, "minimize the children's volume sum", as the one giving the fastest queries in Klosowski et al. (1998), and call the result locally optimal.

**Partial answer.** Read literally, that rule is not a constant-factor approximation, even when each split is the exact best bipartition and under any tie-breaking.

Precisely: for d ∈ {2,3}, every n ≥ 2 and every ε > 0, there is a convex polygon or polytope P and a triangulation or tetrahedralization of P into n simplices (extra vertices only on one edge of P) such that:

  greedy cost ≥ (1−ε)(n/2) · optimum.

Every hierarchy costs at most (n−1) · optimum, so greedy is Θ(n) in the worst case. Cause: one simplex whose box equals the root's box, so greedy peels one leaf per level.

**Evidence.**
- Complete proof in proof.md.
- verify.py checks everything in exact rationals: mesh validity, greedy over all tie-breaks, the exact optimum by subset DP for n ≤ 7, and the bound at n = 1001 (≥ 500.4995 for d = 3).

**Limits.** The rule Klosowski et al. actually used is not broken by this construction: it splits at the mean or median centre along one axis and only picks the axis. On our 3D example with 101 pieces it costs about 1 (mean) and 4 (median) times the optimum, against 50 for the literal rule and for an axis sweep over all split positions. The construction needs a sliver. On random Delaunay triangulations with 4–12 triangles, the median ratio is 1.37 and the largest is 1.97. Polynomial solvability itself stays open.

**Prior work.** No worst-case bound for this rule was found.

**Change.** Anyone seeking a polynomial or approximation algorithm for this problem learns that the locally optimal top-down rule cannot be it.
