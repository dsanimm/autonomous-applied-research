# Proof

## 0. Model

Pairwise disjoint batches I_1, …, I_n of items arrive (each update or delete is a new item, and logically no item ever leaves). U_t = I_1 ∪ … ∪ I_t. A *schedule* O gives for each t a family O_t of sets ("components") with union U_t. A component is *new* at t if it is in O_t but not in O_{t−1} (O_0 = ∅); building S at time t costs w_t(S) ≥ 0. K-Component: minimise total build cost subject to |O_t| ≤ K for all t. Min-Sum: minimise build cost plus Σ_t |O_t|.

Assumptions on the cost, for S, S' ⊆ U_i and i ≤ t (the paper's restrictions for its "general" variant):

* (R1) w_t(S ∪ S') ≤ w_t(S) + w_t(S').
* (R2) if S ≠ U_t then w_t(S \ U_j) ≤ w_t(S) for every j.
* (R3) w_t(S) ≤ w_i(S).

Two special cases satisfy them. *Decreasing weights*: w_t(S) is the sum over x in S of w_t(x), with w_t(x) nonincreasing in t. *LSM*: items are key/value pairs with an optional expiry; w_t(S) sums, over the items of S that have no newer item with the same key in S, the item's weight, or its tombstone weight (at most the item's weight) once expired. A delete is an item with a tombstone value. R1–R3 for LSM: the non-redundant items of S ∪ S' are non-redundant in S or in S'; those of S \ U_j are non-redundant in S; weights only fall. R2 exempts S = U_t, but a rule that drops tombstones only in full merges can violate R3 (a lone tombstone is free at time 1 and costs at time 2), so Theorem 1 as stated does not cover it; `referee_report.md`, section 3, gives a separate argument.

A schedule is *newest-first* if at each t with I_t ≠ ∅ it builds exactly one component, the union of I_t with some i ≥ 0 most recent components (which are destroyed), and builds nothing when I_t = ∅. It is described by numbers σ(t) ≤ t: at time t it builds I_{σ(t)} ∪ … ∪ I_t, where σ(t) = t or σ(t) is the first batch of a current component. Its components form a stack of consecutive blocks. A component is *age-contiguous* if it is I_i ∪ … ∪ I_j for some i ≤ j. Every newest-first schedule uses only age-contiguous components.

## 1. A lemma on intervals

**Lemma 1.** Let each t in {1,…,n} have a death time d(t) in {t+1, t+2, …} ∪ {∞}, and let A(s) = {t ≤ s : d(t) > s}. There is a newest-first σ such that

(a) at every time s the stack has at most |A(s)| components;
(b) for every t there is at most one s with σ(s) ≤ t < s < d(t), and none if d(t) = ∞.

*Proof.* Induction on the number of batches. For one batch take σ = identity: one component, and A contains it. For the step, let a be the oldest batch, and let σ' be the schedule given by induction for the batches a+1, …, n, with A'(s) = A(s) \ {a}. The oldest component of σ' is rebuilt exactly at the times r_1 < r_2 < … at which σ'(r) = a+1, and r_1 = a+1.

*Case d(a) = ∞.* Keep {a} as a separate component forever, and put σ = σ' on later times. The stack has one more component than in σ', and |A(s)| = |A'(s)| + 1. Batch a is never rebuilt.

*Case d(a) finite.* Let r be the last r_j with r_j < d(a) if there is one, and r = r_1 otherwise. Set σ(a) = a. For s > a set σ(s) = a if σ'(s) = a+1 and s ≥ r; otherwise σ(s) = σ'(s). So {a} stays separate before time r, and joins the oldest component at time r. This is a newest-first schedule, since at r everything is merged and afterwards the oldest component starts at a instead of a+1.

(a) At s = a there is one component and a ∈ A(a). If a < s < r, then r > r_1, so r < d(a), hence a ∈ A(s), and the stack has at most |A'(s)| + 1 = |A(s)| components. If s ≥ r the stack has as many components as in σ', at most |A'(s)| ≤ |A(s)|.

(b) For t > a, σ(s) ≤ t holds exactly when σ'(s) ≤ t, so (b) is inherited. Batch a is rebuilt at r and at the later r_j. All later r_j are ≥ d(a): if r < d(a) by choice of r, and if r = r_1 ≥ d(a) because they exceed r_1. So only s = r can satisfy s < d(a). ∎

## 2. Upper bound

**Theorem 1.** For every K ≥ 1 and every cost satisfying R1–R3, some newest-first schedule for K-Component costs at most 2 OPT. If every batch is nonempty, the same holds for Min-Sum.

*Proof.* Let O be an optimal schedule.

*Step 1: nonempty batches.* For K-Component replace O_t by O_{t−1} (as already modified) at every t with I_t = ∅. This is a valid schedule with at most K components at all times. If S is new at time t in the modified schedule, and t⁻ is the previous time with a nonempty batch, then S became new in O at some u with t⁻ < u ≤ t, and w_t(S) ≤ w_u(S) by R3. Different pairs (S,t) give different pairs (S,u), so the cost does not rise. Delete the empty batches and renumber. From now on all batches are nonempty in both problems.

*Step 2: full merges.* Suppose U_s ∈ O_s. It contains I_s, so it is new at s. For u ≥ s, change O_u as follows: remove every component whose current occurrence was built before s; and if any was removed, or the occurrence of U_s built at s is still in O_u, then include U_s in O_u. The result covers U_u: components built after s are unchanged, and any other component of O_u is contained in U_s, or was built at s and is still there. No O_u gets larger. The condition for including U_s, once false, stays false, so U_s is built once, at time s, as before. Nothing else is built that was not built before, so the cost does not rise. Apply this for each such s in increasing order. Afterwards, U_s ∈ O_s implies that all of O_s was built at time s.

*Step 3: applying the lemma.* For each t let N_t be the set of components built by O at time t and c_t their total cost, so the build cost of O is Σ c_t. N_t ≠ ∅ because I_t ≠ ∅ must be covered. Let d(t) be the first time after t at which none of the components built at t is still present, and d(t) = ∞ if there is no such time. If t ∈ A(s), then O_s contains a component whose current occurrence was built at t. Hence |A(s)| ≤ |O_s|. Take σ from Lemma 1. By (a) the newest-first schedule has at most |O_s| components at each time s. So it respects the cap K, and its query cost in Min-Sum is at most that of O.

*Step 4: build cost.* At time s newest-first builds S_s = U_s \ U_{σ(s)−1}. We show

  w_s(S_s) ≤ Σ { c_t : t ∈ A(s), t ≥ σ(s) }.  (1)

If U_s ∈ O_s, then by Step 2 A(s) = {s}, so by (a) the stack is one component, S_s = U_s, and w_s(U_s) ≤ c_s. Otherwise no C in O_s equals U_s. Each item x of S_s, inserted at time t_0 ≥ σ(s), lies in some C in O_s, built at some t with t_0 ≤ t ≤ s, so t ∈ A(s) and t ≥ σ(s). Thus S_s is the union of the sets C \ U_{σ(s)−1} over the components C ∈ O_s built at times t ∈ A(s) with t ≥ σ(s). By R1, then R2, then R3, w_s(S_s) ≤ Σ w_s(C \ U_{σ(s)−1}) ≤ Σ w_s(C) ≤ Σ w_t(C), which is at most the right side of (1).

Sum (1) over s. The term c_t appears once for s = t, and once for each s with σ(s) ≤ t < s < d(t); by Lemma 1(b) there is at most one such s. The total is at most 2 Σ c_t. For Min-Sum add the query cost, which does not exceed that of O. ∎

*Remark (computation).* An optimal newest-first schedule for K-Component takes O(K n³) time once the costs w_t(I_a ∪ … ∪ I_t) are known. Let V_d(a,e) be the least cost of handling batches a..e using only stack positions d, d+1, …, K, counted from the oldest component. The component at position d starts at a and is rebuilt at times a = t_0 < t_1 < …; a shortest-path recursion over these times uses V_{d+1}(t_j + 1, t_{j+1} − 1) in between. So Theorem 1 gives a 2-approximation of the unrestricted optimum in that time.

## 3. Lower bound for K-Component

All instances use decreasing weights in which each item keeps its weight until a specified time and has weight 0 from then on ("dies"). With distinct keys this is exactly an LSM instance with expiry and tombstone weight 0.

**Theorem 2.** For every K ≥ 2 and δ > 0 there is an instance on which every schedule with age-contiguous components (in particular every newest-first schedule) costs more than (2 − δ) OPT.

**K = 2, inserts and deletes only.** Operations: insert h_1, insert h_2, delete h_1, insert h_3, delete h_2, …, insert h_m, delete h_{m−1}. Values have weight 1 and tombstones weight 0; there are 2m−1 operations. *Unrestricted cost m:* always keep the newest value in a component X whose other content is dead, and put everything else in Y. A delete of h_{i−1} goes to the component of h_{i−1}, which does not contain h_i, at cost 0. The next insert goes to that same component at cost 1. Every schedule pays at least 1 per insert, so OPT = m. *Age-contiguous cost at least 2m−1:* a value whose tombstone has been inserted is counted as 0, which only lowers costs. Consider the insert of h_{i+1} and the following delete of h_i. If a component built at the insert contains both h_i and h_{i+1}, the insert costs at least 2. Otherwise the insert costs at least 1. If the delete then builds nothing containing h_{i+1}, the tombstone's component is age-contiguous and contains nothing older than the tombstone, and h_i and h_{i+1} are in different components, giving three components, which is not allowed. So the delete costs at least 1. Each of the m−1 pairs costs at least 2, and h_1 costs 1. Newest-first attains 2m−1 by merging the tombstone with the component of h_{i+1} and everything older, at cost 1. The smallest case m = 2 has costs 2 and 3.

**General K: a gadget.** For r ≥ 1 and 0 < η ≤ 1 define a sequence G_r(η) of insertions. G_1(η) is one item of weight 0. For r ≥ 2, G_r(η) is one item y of weight η/2, followed by N = ⌈2/η⌉ copies of G_{r−1}(η/(2N)); y dies immediately after the last of these insertions. All items of the gadget are dead when it ends.

*(i) Cheap with r free places.* If r places each hold only dead items (or nothing), the gadget can be served in those r places at cost at most η, and afterwards they again hold only dead items. For r = 1 the cost is 0. For r ≥ 2 put y in one place, at cost η/2, and serve each copy in the other r−1 places, at total cost at most N · η/(2N) = η/2.

*(ii) Otherwise expensive.* Consider any schedule (not necessarily age-contiguous), run on any sequence containing G_r(η) as a consecutive block. If the builds during the block cost less than 1 in total, then at some time in the block the cover has r different components, each built during the block and each containing an item of the block. For r = 1, take the component receiving the new item. For r ≥ 2: if each of the N copies had a build containing y, the cost would be at least N η/2 ≥ 1. So there is a copy during which no build contains y. By induction, at some time in this copy there are r−1 components built during the copy, each containing an item of the copy; none contains y. At that time y is in some other component, built after y was inserted and before the copy began. That makes r.

**The instance.** Insert h_1. For i = 1, …, m−1: insert h_{i+1}; then h_i dies; then run G_{K−1}(η), called window i. Each h_i has weight 1 while alive, and η ≤ 1.

*Unrestricted cost at most m(1+η).* Before each insertion of h_{i+1}, one place holds h_i and possibly dead items, and the other K−1 ≥ 1 places hold only dead items or nothing. Put h_{i+1} in one of these, at cost 1. Now h_i is dead, so K−1 places hold only dead items, and window i is served there at cost at most η.

*Age-contiguous cost at least 2m−1.* Insertion of h_{i+1} costs at least 1. Suppose window i costs less than 1. Then no build in the window contains h_{i+1}, which has weight 1 throughout it. By (ii), at some time there are K−1 components built during the window, each containing a window item. Each is age-contiguous and misses h_{i+1}, so it contains nothing older than h_{i+1}. At most one other component C exists, and it must contain both h_i and h_{i+1}. C was not built in the window, so it was built when h_{i+1} was inserted; h_i was then alive, so that step cost at least 2. In all cases the insertion of h_{i+1} together with window i costs at least 2. Adding 1 for h_1 gives 2m−1.

The ratio is at least (2m−1)/(m(1+η)), which tends to 2 as m → ∞ and η → 0. ∎

*Zero weights are not essential.* For a fixed instance, the cost of the explicit schedule and the age-contiguous optimum (a minimum of finitely many sums of weights) are continuous in the weights. Replacing the zero weights, including tombstones, by sufficiently small positive ones changes the ratio as little as desired.

## 4. Min-Sum

**Smallest example.** Batches a, b, c with weights 2, 2, 0, and a drops to 0 at time 3. Unrestricted: {a}; {a},{b}; {a,c},{b}. This costs 2+2+0 in builds and 1+2+2 in queries, total 9. The best newest-first schedule costs 10 (enumerated in `verify.py`).

**Theorem 3.** In Min-Sum with decreasing weights (or LSM with expiry), with all batches nonempty, the worst ratio between the best age-contiguous schedule and the optimum is at least 4/3, and the same bound holds for newest-first.

*Proof.* Let T ≥ 1 be an integer. Insert h_1. For i = 1, …, m−1 insert h_{i+1}, then T items of weight 0 (window i); h_i dies just before the first of them. Each h_i has weight W = T while alive.

*Unrestricted.* Keep two places, one with the living heavy item. As before, h_{i+1} goes to the dead place at cost W and window items go to the place of h_i at cost 0. Period i (h_{i+1} and window i) costs at most W + 2(T+1) = 3T+2, and h_1 costs T+1.

*Age-contiguous.* Consider period i.

Case 1: no build of the period contains both h_i and h_{i+1} at the insertion of h_{i+1}, and no build in the window contains h_{i+1}. At each window step the component with the newest item misses h_{i+1}, so it contains nothing as old as h_{i+1}. The items h_i and h_{i+1} share no component, since such a component would have been built in this period. So there are at least 3 components at each window step, and at least 2 at the insertion. The period costs at least W + 2 + 3T > 4T.

Case 2: otherwise. Let j be the number of window steps at which the cover is a single component. That component contains the newest item and h_{i+1}, so it is built then, at cost at least W. Queries in the period cost at least 1 + 2T − j. If h_i and h_{i+1} were merged at the insertion, builds cost at least 2W + jW, and the total is at least 2W + 2T + 1 + j(W−1) > 4T. If not, builds cost at least W + max(1,j) W, and the total is at least 2W + 2T: for j ≤ 1 it is at least 2W + 1 + 2T − 1, and for j ≥ 2 the excess is (j−1)(W−1) ≥ 0.

So each period costs at least 4T, and the ratio is at least 4T(m−1) / ((m−1)(3T+2) + T + 1), which tends to 4/3 as m and then T grow. ∎

With Theorem 1, the best constant for Min-Sum (nonempty batches) lies in [4/3, 2].
