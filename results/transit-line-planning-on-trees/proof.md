# Setting

G = (V, E) is a finite simple graph, m = |E| ≥ 1, n = |V|. Input: integers 0 ≤ l_e ≤ u_e for each edge (u_e = ∞ allowed), rational costs c_e ≥ 0, a ≥ 0 (cost per run of a line, "cfix") and d ≥ 0 (cost per distinct line, "dfix"). A line is a simple path with at least one edge (a one-vertex path covers nothing and costs ≥ 0, so it can be dropped). A plan gives finitely many lines p positive integer frequencies f_p. Its load on e is F_e = Σ_{p∋e} f_p, and it is feasible if l_e ≤ F_e ≤ u_e for all e. Its cost is

  d·(number of distinct lines) + Σ_p f_p (a + Σ_{e∈p} c_e) = d·|supp f| + a·Σ_p f_p + Σ_e c_e F_e.  (1)

All numbers are written in binary; in the decision problem the budget K is a nonnegative rational. (Inputs with l_e > u_e or K < 0 are rejected at once, and for m = 0 the empty plan is optimal.) A feasible plan always exists (line {e} with frequency l_e).

**Lemma 0 (no upper bound).** For every feasible plan there is a feasible plan of no larger cost, using a subset of the same lines, in which every line contains an edge e with F_e = l_e. In it F_e ≤ Σ_g l_g for every e.

Proof. If some line contains only edges with F_e > l_e, lower its frequency by 1 (delete it at 0). This stays feasible and by (1) does not raise the cost. Total frequency drops, so this stops. Afterwards assign to each line one of its tight edges; the lines assigned to g have total frequency ≤ F_g = l_g. So the total frequency of all lines is ≤ Σ_g l_g, and so is each F_e. ∎

So u_e can be replaced by min(u_e, max(l_e, Σ_g l_g)) = min(u_e, Σ_g l_g) without changing the optimum. From now on all u_e are finite, of polynomial bit length. An optimum exists, since only finitely many plans remain.

# Theorem 1 (trees, d = 0)

**If G is a tree and d = 0, an optimal plan can be computed in time polynomial in n and the bit length of l, u, c, a.**

## Step 1: plans are matchings of edge ends

For a vertex v let E(v) be its incident edges.

*Claim A.* Let F_e be integers with l_e ≤ F_e ≤ u_e and let x_{v,{e,g}} ≥ 0 be integers for each vertex v and each pair e ≠ g in E(v), with
 Σ_{g} x_{v,{e,g}} ≤ F_e for every v and e ∈ E(v). (2)
Then there is a feasible plan with loads F and total frequency Σ_e F_e − Σ_v Σ_{e,g} x_{v,{e,g}}. Conversely, every feasible plan gives such F, x with this total frequency.

Proof. Take F_e copies of each edge e; each copy has one end at each endpoint of e. By (2) we can, at each v, choose x_{v,{e,g}} disjoint pairs (end of a copy of e at v, end of a copy of g at v), with each end used at most once. Join each pair. Every copy has two ends and each end is joined at most once, so the joined copies form components that are sequences or closed sequences of copies. Consecutive copies in a component are copies of two different edges that share the vertex of the join, and a copy is entered and left at different endpoints. So a component is a walk in G that never traverses an edge and then immediately the same edge back. In a tree such a walk repeats no vertex: if it did, take a shortest closed sub-walk; its edges would form a cycle of G or it would contain an immediate reversal. In particular no component is closed. So every component is a simple path, that is a line. Each join lowers the number of components by one, starting from Σ F_e. Conversely, given a plan, let F be its loads and let x_{v,{e,g}} be the total frequency of lines that pass from e to g at v. Then (2) holds, because each run through e uses its end at v for at most one g, and a line with k edges has k − 1 joins. ∎

By (1) with d = 0, the optimum is the minimum of Σ_e (a + c_e) F_e − a Σ x subject to l ≤ F ≤ u and (2). Put s_e = u_e − F_e. The conditions become

 0 ≤ s_e ≤ u_e − l_e, x ≥ 0, s_e + Σ_g x_{v,{e,g}} ≤ u_e for every v and e ∈ E(v), (3)

and the cost is Σ_e (a + c_e) u_e − [Σ_e (a + c_e) s_e + a Σ x]. (4)

Let H be the graph with a node (e, v) for each edge e and endpoint v of e, an arc between the two nodes of e (variable s_e, capacity u_e − l_e, weight a + c_e), and an arc between (e, v) and (g, v) for e ≠ g in E(v) (variable x_{v,{e,g}}, capacity min(u_e, u_g), weight a). H has 2m nodes, no loops and no parallel arcs. Its number N of arcs is m + Σ_v C(deg v, 2) ≤ m + C(m, 2) = C(n, 2), as two edges of a tree share at most one vertex. System (3) says exactly that (s, x) is a *capacitated b-matching* in H with node bounds b(e, v) = u_e. So the optimum is the constant in (4) minus the maximum weight of an integral capacitated b-matching.

Maximum-weight capacitated b-matching is a classical polynomial-time problem (Edmonds; Pulleyblank; Cunningham and Marsh; Anstee; see Schrijver, *Combinatorial Optimization*, chapters 31 and 32). To keep the argument checkable, Step 2 derives this from linear programming and ordinary matching.

## Step 2: solving the b-matching in polynomial time

Let H have arc set A, |A| = N, weights w, capacities k, node bounds b, all integral except w. Multiply w by the product of its denominators; this keeps the length polynomial, so w is integral too. Note N ≥ m ≥ 1. Let P = {y ∈ R^A : 0 ≤ y ≤ k, y(δ(v)) ≤ b(v) for all nodes v}.

*An optimal half-integral y.* Take two copies v', v'' of each node, and for each arc vz two arcs v'z'' and z'v'' of capacity k and weight w; node bounds b. This is a flow problem with integral data (source to every v' and every v'' to the sink with capacity b(v), a source–sink bypass, costs −w), so an integral optimum q can be computed in polynomial time by a polynomial min-cost flow algorithm. Put y_{vz} = (q_{v'z''} + q_{z'v''})/2. Then y ∈ P, and y is optimal over P, since any y* ∈ P gives a solution of the bipartite problem of weight 2 w·y* by using y* on both arcs.

*Claim B (proximity).* Let y be optimal over P with 2y integral. Some maximum-weight integral point z of P satisfies |z_a − y_a| ≤ N for all a ∈ A.

Proof. Among the optimal integral points choose z with Σ|z_a − y_a| minimum. Let D = 2(z − y), an integer vector. Take |D_a| copies of each arc a, red if D_a > 0 and blue if D_a < 0; all copies of one arc have the same colour. At each node, pair as many red ends with blue ends as possible; the ends left unpaired at a node then all have one colour. The pairing divides the copies into *trails* (open or closed) in which colours alternate. Among all such pairings choose one with the maximum number of trails.

(i) *A trail contains at most 2 copies of any arc.* Otherwise it traverses copies of some arc vz twice in the same direction, say v → z. Both copies have the same colour. The trail then reads P (v→z) R (v→z) S, where R is not empty, because paired copies have different colours. Re-pair at z: let the first copy's end at z take over what followed the second copy (or stay unpaired if nothing followed), and pair the second copy's end at z with the first copy of R. Pairs remain red-blue and the same number of ends is unpaired with the same colours, but the trail has split into P (v→z) S and the closed trail R (v→z). This contradicts the maximality. (If the trail is closed, the same step splits it in two.)

(ii) *Any union Q of trails can be exchanged.* Let q_a be the number of copies of a in Q, with sign + for red and − for blue. Then q_a lies between 0 and D_a. For a node v, the paired ends in Q cancel in q(δ(v)), so q(δ(v)) is, up to sign, the number of unpaired ends of Q at v; all unpaired ends at v have one colour, so q(δ(v)) lies between 0 and D(δ(v)). Hence y + q/2 and z − q/2 lie coordinatewise between y and z, and their node sums lie between those of y and z. Both are therefore in P.

(iii) *There are at most N trails.* Suppose there are N + 1. Their signed vectors, taken mod 2, are N + 1 vectors in GF(2)^N, so some non-empty set Q of trails has q ≡ 0 mod 2. Then q/2 is integral, and q ≠ 0, because copies of one arc never cancel. By (ii) y + q/2 ∈ P, so w·q ≤ 0 by optimality of y. By (ii) z − q/2 is an integral point of P, and its weight is ≥ w·z, so it is optimal. It is strictly closer to y than z, a contradiction.

By (i) and (iii) |D_a| ≤ 2N, so |z_a − y_a| ≤ N. ∎

*Reduction to small numbers.* Put L_a = max(0, ⌈y_a⌉ − N) and K_a = min(k_a, ⌊y_a⌋ + N). By Claim B some optimum has L ≤ z ≤ K. (An integer within N of the half-integral y_a lies in [⌈y_a⌉ − N, ⌊y_a⌋ + N]. As N ≥ 1, also L_a ≤ y_a and L_a ≤ K_a.) Write z = L + z'. Then z' is a maximum-weight capacitated b-matching with capacities K_a − L_a ≤ 2N and node bounds b'(v) = min(b(v) − L(δ(v)), Σ_{a∋v}(K_a − L_a)). Here b(v) − L(δ(v)) ≥ 0 since L ≤ y, and taking the minimum changes nothing, since z'(δ(v)) never exceeds the second term. All numbers in this problem are now at most 2N².

*Reduction to ordinary matching.* Replace node v by b'(v) copies. For each arc a = vz and each i ≤ K_a − L_a add two new nodes p, q with an arc pq of weight 2Z, arcs from p to all copies of v and arcs from q to all copies of z, each of weight Z + w_a, where Z = 1 + max(0, max w). In a maximum-weight matching we may assume for every such gadget that either pq is used (weight 2Z) or both p and q are matched to node copies (weight 2Z + 2w_a): if only one of them is matched outside, or neither is matched, using pq instead gains weight, as Z + w_a < 2Z. So the maximum matching weight is 2Z·(number of gadgets) + 2·(maximum weight of z'), and the matching gives z' directly. The graph has polynomially many nodes, so Edmonds' algorithm solves it in polynomial time.

## Step 3: writing down the lines

From z we get F and x. Start with the lines {e} of frequency F_e and treat the vertices one after another. When v is reached, no join at v has been made, so the current lines ending at v through e have total frequency F_e. For each pair e ≠ g in E(v), join a line ending at v through e with one ending at v through g, at the largest possible common frequency, until x_{v,{e,g}} joins have been made; (2) guarantees enough lines. Each step exhausts a pair or a line class, and in a tree a path is determined by its two ends, so at most n − 1 classes end at v before the step. Identical paths are merged. So there are at most C(n, 2) distinct lines at all times, every step takes polynomial time, and by Claim A the result is an optimal plan. ∎

*Remark.* The assumption that every path may be used is needed: with a prescribed line pool on a tree the problem is NP-hard (Torres, Torres, Borndörfer, Pfetsch, Line Planning on Tree Networks with Applications to the Quito Trolebús System, Proposition 7). For d > 0 it is NP-hard on paths and on stars (Heinrich, Schiewe, Seebach).

# Theorem 2 (every graph, every d ≥ 0)

**Let the optimal plan be chosen with the fewest distinct lines, s. Then 2^s ≤ (s + 1)^m, hence s < 2m·log₂(4m). The decision problem "is there a feasible plan of cost at most K?" is therefore in NP.**

*Exchange.* Let f be any feasible plan with set S of lines, |S| = s, and suppose 2^s > (s + 1)^m. For X ⊆ S let σ(X) ∈ {0, …, s}^m count, for each edge, the lines of X that contain it. There are more subsets than possible values, so σ(X) = σ(Y) for some X ≠ Y. Remove X ∩ Y from both; σ(X) = σ(Y) still holds, X and Y are disjoint and not both empty. If one were empty, the other would be a non-empty set of lines covering no edge, which is impossible. So both are non-empty. Name them so that |X| ≥ |Y|, let t = min_{p∈X} f_p ≥ 1, lower f by t on X and raise it by t on Y. All loads are unchanged, so the plan stays feasible. Total frequency changes by t(|Y| − |X|) ≤ 0. No line outside S is used and at least one line of X disappears. By (1) the cost does not rise (a ≥ 0, d ≥ 0), and the number of distinct lines falls.

So an optimal plan with fewest distinct lines satisfies 2^s ≤ (s + 1)^m, i.e. s ≤ m·log₂(s + 1).

*Closed form.* Let t = 2m·log₂(4m). The function s ↦ s − m·log₂(s + 1) is increasing for s + 1 ≥ m/ln 2, and t + 1 ≥ 4m + 1 is in that range. At s = t it is positive: this means 2^{t/m} = 16m² > t + 1, and t + 1 = 2m(2 + log₂ m) + 1 ≤ 2m(m + 1) + 1 ≤ 5m² < 16m², using log₂ m ≤ m − 1. So s ≥ t would contradict s ≤ m·log₂(s + 1).

*Certificate.* If a plan of cost ≤ K exists, apply Lemma 0, then the exchange until 2^s ≤ (s + 1)^m. The exchange keeps all loads. We get a plan of cost ≤ K with fewer than 2m·log₂(4m) lines (none if all l_e = 0 and the plan is empty), each frequency at most min over its edges of F_e ≤ Σ_g l_g. Listing the lines (each a sequence of at most n vertices) and frequencies takes polynomially many bits; feasibility and cost are checked by direct arithmetic. ∎

*Remark.* For s ≥ 1 and m = 1 the inequality 2^s ≤ s + 1 gives s = 1, which is exact. The proof uses only that a line covers at least one edge and that being a line can be checked in polynomial time. Together with the hardness known before, the decision version is NP-complete.

*Known theorem.* The bound on s is not new as mathematics. Take an optimal plan, fix its loads F and its set S of lines, and minimise total frequency over integer x ≥ 0 on S with loads F. The constraint matrix is a 0/1 matrix of rank at most m, so Theorem 1 of Aliev, De Loera, Eisenbrand, Oertel and Weismantel (arXiv 1712.08923) gives an optimal x with at most 2m·log₂(2√m) = m·log₂(4m) lines; it costs no more than the plan, since a, d ≥ 0. The exchange argument above is an elementary replacement with a weaker constant.
