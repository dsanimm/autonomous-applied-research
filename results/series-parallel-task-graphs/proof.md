# Proofs

## Conventions

A network is a finite strict partial order G on a task set V with durations t > 0. T(G) is the largest total duration of a chain. An SP extension H of G is a series-parallel order on V containing G. An SP order has a binary decomposition tree: leaves are tasks, and every inner node is either *series* (everything in the first child precedes everything in the second) or *parallel* (nothing in one child is comparable with anything in the other). For a node X, cost(X) is the longest chain inside X; cost is the sum over the children at a series node and the maximum at a parallel node. A restriction of an SP order to a subset is SP.

Let ρ* be the supremum over all networks of min over SP extensions H of T(H)/T(G).

**Theorem 1.** Every nonempty network has an SP extension H with T(H) < 4 T(G). For rational durations in binary it can be computed in polynomial time.

**Theorem 2.** For every ε > 0 there is a network all of whose SP extensions have T(H) ≥ (20/9 − ε) T(G). For example, there is one with integer durations from {1, 20, 8000, 12000} and T(G) = 400000 whose SP extensions all have T(H) > 2.11 T(G).

So 20/9 ≤ ρ* ≤ 4.

**Theorem 3.** For k ≥ 1 let G_k have tasks A_1..A_k, B_1..B_k with A_i before B_j iff i ≤ j, t(A_i) = i, t(B_i) = k+1−i. Then T(G_k) = k+1 and the best SP extension has length exactly 2k. (k = 3 is the six-task network published on 21 December 2026.)

## Proof of Theorem 1

Let T = T(G). Let s(v) be the largest total duration of a chain ending just before v (0 if none), and I(v) = [s(v), s(v)+t(v)] ⊂ [0,T]. If u precedes v in G, then s(v) ≥ s(u)+t(u), so I(u) ends no later than I(v) starts.

*Cells.* Cells are the closed intervals [iT/2^j, (i+1)T/2^j], j ≥ 0, 0 ≤ i < 2^j. Two cells are nested or have disjoint interiors. Assign v to a largest cell C(v) contained in I(v), leftmost on ties. If C(v) has length s, then t(v) < 4s, unless s = T and t(v) = T. Indeed, if s < T, no cell of length 2s lies in I(v), while any interval in [0,T] of length at least 4s contains a full cell of length 2s.

*The order H.* Put u before v in H iff C(u) and C(v) have disjoint interiors and C(u) is to the left. This is an SP order: the tasks assigned to cells inside C are ordered as (the antichain of tasks assigned to C) in parallel with (the tasks of the left half of C, in series before the tasks of the right half).

*H extends G.* If u precedes v in G, then I(u) is to the left of I(v), they share at most a point, C(u) ⊂ I(u) and C(v) ⊂ I(v), and cells have positive length. So C(u) is left of C(v) with disjoint interiors.

*Length.* Let c(C) be the longest H-chain among tasks assigned inside C. Then c(C) = max(longest task assigned to C, c(left half) + c(right half)). Only finitely many cells are used, so by induction from the smallest used cells upwards, c(C) < 4|C|: tasks assigned to C are shorter than 4|C|, and the sum is less than 4(|C|/2 + |C|/2). (An empty cell has c = 0.) For C = [0,T] this gives T(H) < 4T.

*Time.* The s(v) come from one longest-path pass. The length of C(v) exceeds t(v)/4, so finding C(v) takes at most 2 + log2(T/t(v)) halvings; at width w only the first cell starting at or after s(v), index ceil(s(v)/w), has to be tested. After scaling by the product of the denominators all durations and path lengths are integers of polynomial length, and the cells add a denominator 2^j with j polynomial in the input length. ∎

## Proof of Theorem 2

Fix integers a ≥ 2, b ≥ a and m ≥ 3b. The tasks are all intervals [s, s+ℓ] with integer s, 0 ≤ s ≤ m−ℓ, and ℓ ∈ {1, a, 2b, 3b} (one task per pair (s,ℓ)). The duration is ℓ, and I precedes J iff I ends no later than J starts. A chain is a set of intervals with disjoint interiors in [0,m], so T(G) = m. Call the tasks u_i = [i−1,i], i = 1..m, *units*; they form a chain.

Let H be any SP extension, with a fixed decomposition tree, and K = T(H).

### Visible nodes

A tree node is *visible* if (i) it contains a unit, or (ii) it contains no unit, but its parent is a series node that contains a unit. The root is visible.

**Fact 1.** If X is visible, every unit outside X is before all of X or after all of X in H. The units before X are u_1..u_l and the units after X are u_{r+1}..u_m, for some l = l(X) ≤ r = r(X). The units in X are u_{l+1}..u_r.

*Proof.* Let u be a unit outside X and W the lowest node containing u and X. If W is series, the first claim holds. Suppose W is parallel. The child of W containing X contains no unit, because such a unit would be incomparable to u. So X is of type (ii), and its parent contains a unit; hence that parent is W, which is not series, a contradiction. If u_i is before X and j < i, then u_j is before u_i, so u_j is neither in X nor after X; so it is before X. The same holds on the other side. ∎

If Y ⊂ X are both visible, then l(X) ≤ l(Y) ≤ r(Y) ≤ r(X).

**Fact 2.** If X, Y are disjoint visible nodes, one is entirely before the other in H. If X is before Y, then r(X) ≤ l(Y).

*Proof.* Let W be their lowest common ancestor. If W is series, the first claim holds. Suppose W is parallel. Its two children cannot both contain units. Say the child W_X containing X has none. Then X is of type (ii), and its parent contains a unit, so the parent is not inside W_X; it is W, which is not series, a contradiction. For the second claim, a unit in X or before X is before Y. ∎

Consequently, the costs of pairwise disjoint visible nodes inside a visible node X add up to at most cost(X). Units themselves are visible nodes of cost 1.

**Fact 3.** For every task v = [s, s+ℓ] there is a visible node X with cost(X) ≥ ℓ and s ≤ l(X) ≤ r(X) ≤ s+ℓ.

*Proof.* If v is a unit, take X = v. Otherwise let Z be the lowest ancestor of v containing a unit, and Z_1 the child of Z containing v; Z_1 has no unit.

*Z parallel.* Take X = Z. Its units are incomparable to v in H, hence in G. The unit u_i is incomparable to v in G iff s+1 ≤ i ≤ s+ℓ. So l(X) ≥ s and r(X) ≤ s+ℓ.

*Z series.* Take X = Z_1, which is of type (ii), so l(X) = r(X) = l. If l ≥ 1, then u_l is before v in H, so u_l is not after v in G: l−1 < s+ℓ, that is, l ≤ s+ℓ. If l < m, then u_{l+1} is after v in H, so it is not before v in G: l+1 > s, that is, l ≥ s. The cases l = 0 and l = m are trivial for the respective inequality.

In both cases v ∈ X, so cost(X) ≥ ℓ. ∎

### Levels

For c ∈ {a, 2b, 3b} let A_c be the set of visible nodes of cost at least c that contain no smaller visible node of cost at least c. Members of A_c are pairwise disjoint, and by Fact 2 they are ordered X_1, ..., X_n, with l and r nondecreasing. Every visible node of cost at least c contains a member of A_c.

**Fact 4.** n ≥ 1, r(X_1) ≤ c, m − l(X_n) ≤ c, and r(X_{i+1}) − l(X_i) ≤ c+1 for 1 ≤ i < n. If G_c is the number of units in no member of A_c, then 2m − G_c ≤ (n+1)(c+1).

*Proof.* By Fact 3, every interval [s,s+c] with integer s in [0,m−c] contains [l(X_j), r(X_j)] for some j. With s = 0: r(X_1) ≤ r(X_j) ≤ c. With s = m−c: l(X_n) ≥ m−c. If r(X_{i+1}) − l(X_i) ≥ c+2, take s = l(X_i)+1; then s+c ≤ r(X_{i+1})−1. The X_j found has l(X_j) > l(X_i), so j > i, and r(X_j) < r(X_{i+1}), so j < i+1, a contradiction. Now add these n+1 inequalities. Every member's units are counted twice and every other unit once, so the left side is 2(m−G_c) + G_c = 2m − G_c. ∎

### Gaps are expensive

Put θ = a/(a+1).

**Fact 5.** Let X be a visible node with cost(X) ≥ a, and let B_1 < ... < B_k (k ≥ 0) be pairwise disjoint visible nodes inside X, each of cost at least a. The units of X in no B_j fall into k+1 gaps: before B_1, between consecutive B_j, and after B_k. In a gap with g units, there are pairwise disjoint visible nodes, disjoint from all B_j, inside X and lying in this gap in the order H, with total cost φ ≥ 2θg − a.

*Proof.* A member of A_a cannot strictly contain X or any B_j, by minimality. So each member of A_a is inside some B_j, or inside X and in one gap, or outside X. Let W_1..W_h be the members in the given gap and f the number of units in the gap in none of them. Take these members and these f units; φ ≥ ha + f. Let the gap's units be u_{p+1}..u_{p'}, g = p'−p. Let W_0 be the last member of A_a before the gap and W_{h+1} the first after it, if they exist. Then r(W_0) ≤ p, because W_0 is inside or before B_j (or before X, for the first gap); similarly l(W_{h+1}) ≥ p'.

*h ≥ 1.* By Fact 4, r(W_1) − p ≤ r(W_1) − l(W_0) ≤ a+1, or r(W_1) ≤ a if W_0 does not exist. Also r(W_{i+1}) − l(W_i) ≤ a+1, and p' − l(W_h) ≤ a+1 likewise. Adding these h+1 inequalities gives 2g − f ≤ (h+1)(a+1), so 2θg ≤ θf + (h+1)a ≤ φ + a.

*h = 0.* Then f = g. W_0 or W_1 exists because A_a is not empty, and Fact 4 gives g ≤ a+1. So 2θg ≤ θg + a ≤ φ + a. ∎

### Combining the levels

Let n = |A_{3b}| and N = |A_{2b}|. A member of A_{2b} cannot strictly contain a member of A_{3b}, so it lies inside a member of A_{3b} or is disjoint from all of them. For X ∈ A_{3b}, let r_X ≥ 1 be the number of members of A_{2b} inside X and g_X the number of units of X in none of them. Let q be the number of members of A_{2b} outside all X ∈ A_{3b}, and g_o the number of units in no member of A_{3b} or A_{2b}. Let G and G' be the numbers of units in no member of A_{3b} and in no member of A_{2b} respectively. Then

N = q + Σ r_X, G' = g_o + Σ g_X, n ≤ N.

*Inside X ∈ A_{3b}.* By definition cost(X) ≥ 3b. By Fact 5 with the members of A_{2b} inside X as the B_j, cost(X) ≥ 2b r_X + 2θ g_X − a(r_X+1). Hence

(1) cost(X) ≥ (4/3)b + (4/3)b r_X + (2/3)θ g_X − a(r_X+1).

For r_X = 1, take 2/3 of the first bound plus 1/3 of the second: 2b + (2/3)b = (8/3)b. For r_X ≥ 2, use the second bound alone, since 2b r_X ≥ (4/3)b + (4/3)b r_X.

*Outside.* Let D = K − Σ_{X∈A_{3b}} cost(X). Apply Fact 5 to the root in two ways. With the B_j being the members of A_{3b}: D ≥ 2θG − a(n+1). With the B_j being the members of A_{3b} and the q outer members of A_{2b}: D ≥ 2bq + 2θ g_o − a(n+q+1). Taking 2/9 of the first plus 7/9 of the second, and using 14/9 ≥ 4/3 ≥ 2/3,

(2) D ≥ (4/9)θG + (4/3)b q + (2/3)θ g_o − a(n+q+1).

Adding (1) over all X and (2):

(3) K ≥ (4/3)b n + (4/3)b N + θ((4/9)G + (2/3)G') − a(N + 2n + 1).

Fact 4 for c = 3b, multiplied by 4/9, gives (4/3)b n ≥ (4/9)(2m − G) − (4/9)(3b+1+n).
Fact 4 for c = 2b, multiplied by 2/3, gives (4/3)b N ≥ (2/3)(2m − G') − (2/3)(2b+1+N).

Insert both in (3). The main terms give (8/9 + 12/9)m = (20/9)m. Using G, G' ≤ m, 1−θ = 1/(a+1) and n ≤ N,

K ≥ (20/9)m − (10/9)m/(a+1) − (8/3)b − 10/9 − (10/9)N − a(3N+1).

If K > 3m, there is nothing to prove. Otherwise 2bN ≤ K ≤ 3m, so N ≤ 3m/(2b), and

(4) K/m ≥ 20/9 − 10/(9(a+1)) − (3/(2b))(3a + 10/9) − ((8/3)b + a + 10/9)/m.

Letting first m, then b, then a grow proves the first statement. With a = 20, b = 4000, m = 400000 the right side is 2.2222 − 0.0530 − 0.0230 − 0.0268 > 2.11. ∎

## Proof of Theorem 3

The chains of G_k are single tasks and pairs A_i, B_j with i ≤ j, of duration i + k+1−j ≤ k+1. So T(G_k) = k+1. Putting all A_i before all B_j is an SP extension of length k + k = 2k.

*Lower bound.* For 1 ≤ p ≤ q ≤ k let S(p,q) = {A_p..A_q, B_p..B_q}. We show by induction on q−p that every SP order on S(p,q) extending G_k has length at least q+k+1−p. The case p = 1, q = k gives 2k.

If p = q, A_p precedes B_p, with total k+1. Let p < q. The order is connected (A_p is below every B, B_q is above every A), so the top of the decomposition is a series node: a nonempty down-set D followed by a nonempty up-set U. D contains some A, since every B_j has A_p below it; U contains some B, since every A_i has B_q above it. Let x be the largest index with A_x ∈ D and y the smallest index with B_y ∈ U.

- cost(D) ≥ x. If y > p, then B_p..B_{y−1} are in D, hence so are A_p..A_{y−1}; so D contains S(p,y−1) and cost(D) ≥ (y−1)+k+1−p = y+k−p.
- cost(U) ≥ k+1−y. If x < q, then A_{x+1}..A_q are in U, hence so are B_{x+1}..B_q; so U contains S(x+1,q) and cost(U) ≥ q+k+1−(x+1) = q+k−x.

The length is cost(D)+cost(U):

- y = p, x = q: at least q + k+1−p.
- y = p, x < q: at least x + q+k−x = q+k ≥ q+k+1−p.
- y > p, x = q: at least (y+k−p) + (k+1−y) = 2k+1−p ≥ q+k+1−p.
- y > p, x < q: at least (y+k−p) + (q+k−x) ≥ q+k+1−p, because y+k−1 ≥ x. ∎
