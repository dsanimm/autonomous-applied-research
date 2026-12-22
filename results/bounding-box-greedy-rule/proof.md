# Proof

## Setting
T is a set of n ≥ 2 interior-disjoint d-simplices (d = 2 or 3). For a nonempty S ⊆ T let β(S) be the axis-parallel bounding box of ∪S and |β(S)| its d-volume. A hierarchy H is a full binary tree whose leaves are the elements of T. Each node stands for the set of leaves below it. Its cost is cost(H) = Σ_{nodes v} |β(v)|, with leaves included, as in Abrahamsen–Halperin, *Ten Problems in Geobotics*, Problem BoundingVolumeHierarchy. OPT = min_H cost(H).

**Greedy** (the "minimize the sum of the volumes of the two children" rule, in its strongest form): at a node S with |S| ≥ 2, pick any bipartition (X, Y) of S into nonempty parts that minimizes |β(X)| + |β(Y)|, then recurse. All tie-breakings are allowed.

**Hypotheses.**
- (H1) Some t* ∈ T has β({t*}) = β(T). Write A = |β(T)| > 0.
- (H2) No two distinct elements of T have the same bounding box (as rectangles or boxes).

## Lemma 1
Assume (H1). Let S ∋ t* with |S| ≥ 2. Every bipartition (X, Y) with t* ∈ X has |β(X)| = A.

*Proof.* β({t*}) ⊆ β(X) ⊆ β(T) = β({t*}). ∎

## Lemma 2
Assume (H1) and (H2). For S ∋ t* with |S| ≥ 2, every greedy choice at S is (S∖{ℓ}, {ℓ}) for a single leaf ℓ ≠ t*.

*Proof.* By Lemma 1, the objective is A + |β(Y)|, where Y ranges over the nonempty subsets of R = S∖{t*}. For every ℓ ∈ Y we have β(Y) ⊇ β({ℓ}), so the minimum is m = min_{ℓ∈R} |β({ℓ})|, and singletons attain it.

Suppose |Y| ≥ 2 and |β(Y)| = m. Pick ℓ ∈ Y. Then β(Y) ⊇ β({ℓ}) and |β({ℓ})| ≥ m = |β(Y)|. A box contained in another box with equal positive volume equals it, so β({ℓ}) = β(Y) for every ℓ ∈ Y. Then two distinct elements of Y have identical boxes, which contradicts (H2). Volumes are positive because nondegenerate simplices have full-dimensional boxes. ∎

## Theorem
Under (H1) and (H2), every greedy hierarchy G has cost(G) = (n−1)A + Σ_{ℓ∈T} |β({ℓ})| ≥ nA.

Let C = T∖{t*}, with V_C = |β(C)|. Then 2A ≤ OPT ≤ 2A + (2n−3)V_C. Hence

  cost(G)/OPT ≥ nA / (2A + (2n−3)V_C).

*Proof.*
- **Greedy cost.** The root contains t*. By Lemma 2, each internal node that contains t* has one child that is a single leaf and one child that contains t*. So the internal nodes form a chain of n−1 nodes, and each contains t*. By Lemma 1 (or (H1)), each has box volume A. Adding the leaves gives the formula. The bound ≥ nA uses |β({t*})| = A.
- **Lower bound on OPT.** Any hierarchy has a root of volume A and a leaf t* of volume A, and these are distinct nodes because n ≥ 2.
- **Upper bound on OPT.** Take the hierarchy with root children {t*} and C, where C is organized by any full binary tree. Its cost is A + A + Σ_{v ⊆ C} |β(v)|. The subtree on C has 2(n−1)−1 = 2n−3 nodes, and each has a box inside β(C). ∎

**Corollary (Θ(n)).** Any hierarchy H on any instance has n−1 internal nodes, each with |β| ≤ A. So cost(H) ≤ (n−1)A + L, where L = Σ_ℓ |β({ℓ})|. Also OPT ≥ A + L, since the root and the n leaves are distinct nodes. Hence cost(H)/OPT ≤ ((n−1)A + L)/(A + L) ≤ n−1 for every hierarchy, greedy included. With the theorem and the construction below, the worst-case greedy/OPT ratio therefore lies in [n/2 − o(1), n−1]. On these instances greedy is no better than an arbitrary hierarchy, up to a factor of 2.

## Construction (both hypotheses hold, and P is convex)
Fix integers k ≥ 1 (so n = k+1) and W ≥ max(k, 2).

**d = 2.** Let u = (0,1), s_j = (j,0) for j = 0..k, and apex a = (W,W). Take
- T_j = (u, s_j, s_{j+1}) for j = 0..k−1, and
- t* = (u, s_k, a).

The polygon P = conv{(0,0), (k,0), (W,W), (0,1)} is a convex quadrilateral. T is a triangulation of P whose only extra vertices s_1..s_{k−1} lie on the edge [(0,0),(k,0)] of P. The T_j are the triangles of the fan from u over the subdivided segment [s_0, s_k]. Consecutive ones share the edge u s_{j+1}, and t* shares the full edge u s_k with T_{k−1}, so T is edge-to-edge.

- (H1): β(t*) = [0,W]×[0,W] contains every vertex.
- (H2): β(T_j) = [0, j+1]×[0,1] are distinct, and differ from β(t*).
- V_C = k.

**d = 3.** Let u = (0,1,0), w = (0,0,1), s_j = (j,0,0), and a = (W,W,W). Take
- T_j = (u, w, s_j, s_{j+1}) for j = 0..k−1, and
- t* = (u, w, s_k, a).

The T_j tile the corner simplex conv{0, k e1, e2, e3} as cones from the edge uw over the subdivided segment [0, k e1]. Consecutive ones share the face (u, w, s_{j+1}), and t* shares the face (u, w, s_k).

P = corner ∪ t* is convex. The segment from 0 to a meets the plane x/k + y + z = 1 at the point (k/(2k+1))(1,1,1). Its barycentric coordinates in the shared face are (1, k, k)/(2k+1), all positive, so P = conv{0, k e1, e2, e3, a}.

- (H1): β(t*) = [0,W]³.
- (H2): β(T_j) = [0, j+1]×[0,1]×[0,1] are distinct, and differ from β(t*) because W ≥ 2.
- V_C = k.

**Numbers.** With A = W^d, the ratio is at least (k+1)W^d / (2W^d + (2k−1)k). For a fixed n it tends to n/2 as W → ∞. For example, d = 3, n = 1001, W = 10^5 gives ≥ 500.4999…

## What verify.py checks independently (exact rationals)
- Simplex validity: pairwise interior-disjointness (exact separating axes), no T-junction vertices, measure sum, and convexity of P.
- Brute-force greedy over every tie-breaking, and exact OPT by subset DP, for k ≤ 6 and both d. The greedy cost equals the formula exactly, and OPT lies in [2A, 2A + (2n−3)V_C].
- 60 random perturbed instances (s_j moved to random rational x positions).
- (H1), (H2) and the bound for k = 300 and k = 1000.
