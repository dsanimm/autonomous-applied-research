# Refutation of Conjecture 4.1 of arXiv:2405.12034 (v2)

## Setting (Section 2 of that paper)
There are m counters, initially 0. Item i has a hash set h(i). The sets h(i) are independent and uniform over the d-subsets of the counters (Assumption 2.1). When item i arrives, every counter in h(i) whose value equals min over h(i) rises by 1. The estimate of i is min over h(i), and its error is the estimate minus the true count. e\*(t) is the error of an item absent from the stream after t steps of a stream of pairwise distinct items ("all-distinct stream").

**Conjecture 4.1 (verbatim).** "Under Assumption 2.1, for any item i and stream r, the following inequality holds: E[e_i(t, r)] ≤ E[e\*(t)]."

Below, i is always an item absent from r, so its error is min over a uniform d-set Q independent of the counters. Write s = m−d and X_i for the complement of h(i), so |X_i| = s.

## 0. One small counterexample
m=9, d=7, r = a b c d a b, t=6. Summing over all 36^4 choices of (h(b),h(c),h(d),Q), with h(a) fixed by symmetry, gives E[e_i(6,r)] = 68863/31104 = 2.21396. The exact Markov chain for the all-distinct stream gives E[e\*(6)] = 66849247/30233088 = 2.21113. (`verify.py`, check A.)

## 1. d = m−1: a fixed 12-step stream works for every m ≥ 12
Now X_i is a single counter x_i, uniform on m values.

**Gap process.** After any step the state is either flat (all counters equal) or one counter c is g≥1 below all the others, which are equal. From flat, item i leaves x_i one behind: g=1, c=x_i, and the minimum L is unchanged. From (c,g) with x_i ≠ c, the chosen set contains c, whose value is the strict minimum, so only c rises: g falls by 1 and L rises by 1. From (c,g) with x_i = c, all others rise: g rises by 1 and L is unchanged. By induction t = 2L+g. The absent item reads L+g if x_Q = c (probability 1/m) and L otherwise, so

E[error at t] = t/2 − E[g(t)]·(1/2 − 1/m).    (1)

For m ≥ 3 a smaller E[g] therefore means a larger error.

**The stream** r = a a b c d d e e a a b c (t=12). Only the partition of {a,b,c,d,e} induced by equality of x-values matters. A partition with k blocks has probability m(m−1)…(m−k+1)/m^5. Running the gap process on all 52 partitions and adding gives

G_r = E[g(12)] = 4(7m²−6m+2)/m⁴.

(If all five values differ, or exactly two coincide, the final gap is 0. That is why there is no 1/m term.) G_r is a polynomial of degree at most 4 in 1/m, so equality with exhaustive enumeration at the five values m=4,…,8 (check B1) also proves the formula.

**All-distinct stream.** g is a birth–death chain: 0→1 with probability 1, and g→g+1 with probability 1/m or g→g−1 with probability 1−1/m for g≥1. Twelve steps from 0 give

G\* = 2/m + 2/m² + 4/m³ + 8/m⁴ + 16/m⁵ + 32/m⁶ − 200/m⁷ + 260/m⁸ − 140/m⁹ + 28/m¹⁰.

**Comparison.** m¹¹(G\*−G_r) = 2m¹⁰ − 26m⁹ + 28m⁸ + 16m⁶ + 32m⁵ − 200m⁴ + 260m³ − 140m² + 28m. Substituting m = 12+x gives a polynomial in x with coefficients 2, 214, 10180, 282624, 5048080, 60190880, 479618488, 2469003140, 7506157828, 10632147388, 1771947408, all positive. So G_r < G\* and, by (1), E[e_i(12,r)] > E[e\*(12)] for every m ≥ 12. ∎

## 2. d ≤ m−2: the excess can grow linearly in t
Let r be the round-robin stream a b c d a b c d …. Put
- p = 1 − C(m−s,s)/C(m,s), the probability that two independent s-sets intersect,
- q = 1/C(m,s), the probability that they are equal,
- μ = 2 + p(1−s/m) − 2q.

**Theorem 2.** For 1 ≤ d < m and t ≥ 1:
(i) E[e_i(t,r)] ≥ (1−15p²)·⌊(t−1)/2⌋;
(ii) E[e\*(t)] ≤ (t+2)/μ.
Hence if μ(1−15p²) > 2, then E[e_i(t,r)] − E[e\*(t)] grows at least linearly in t. This holds for every fixed s ≥ 2 and all large m. For s=2 it holds for every m ≥ 125.

**Proof of (i).** For two of the six pairs of items, the two events "the X-sets intersect" are independent: this is clear if the pairs are disjoint, and if they share an item, condition on that item's set. So the probability that at least two pairs intersect is at most C(6,2)p² = 15p². The error is nonnegative, so it suffices to show min_c y_c(t) ≥ ⌊(t−1)/2⌋ when at most one pair intersects.

*Flat state, then items u,v with X_u∩X_v = ∅.* After u, X_u is one behind. The set h(v) ⊇ X_u has its minimum exactly on X_u, so X_u catches up. The state is flat again after 2 steps, one level higher.

*Flat state (level 0), then u,v,w with Z = X_u∩X_v ≠ ∅, X_u ≠ X_v and X_w disjoint from X_u.* After u, X_u is at 0 and the rest at 1. Then v raises X_u∖Z ≠ ∅ to 1, leaving Z at 0. Then h(w) ⊇ Z raises Z to 1. The state is flat after 3 steps at level 1.

*Flat state (level 0), then u,v,w,z with X_u = X_v and X_w, X_z disjoint from X_u.* After u the levels on X_u and off X_u are 0,1; after v they are 0,2; after w they are 1,2; after z they are 2,2. The state is flat after 4 steps at level 2, and the minima 0,0,1,2 are at least ⌊(t−1)/2⌋ at t=1,…,4.

Start flat at t=0. While the state is flat at even times, the consecutive pairs used are (a,b),(c,d). If neither intersects, min = ⌊t/2⌋ for all t. If (a,b) is the only intersecting pair and X_a≠X_b, the state is flat at t=3 with level 1. From then on the consecutive pairs are (d,a),(b,c),(d,a),…, which are disjoint, so min = 1+⌊(t−3)/2⌋ = ⌊(t−1)/2⌋ for t≥3, and ⌊(t−1)/2⌋ ≤ 0 for t≤2. If (c,d) is the only intersecting pair and X_c≠X_d, the state is flat at t=2 (level 1) and at t=5 (level 2), and afterwards the pairs are (b,c),(d,a),…, so again min ≥ ⌊(t−1)/2⌋. If the intersecting pair has equal sets, the third case applies to that pair and the two items after it, no parity change occurs, and every 4 steps gain 2 levels, so min ≥ ⌊(t−1)/2⌋. ∎

**Proof of (ii).** Let M(t) be the largest counter value, so e\*(t) ≤ M(t). M rises exactly when all counters of the arriving set S equal M. Right after such a rise, the set of counters at the new maximum is exactly S. The first rise is at step 1. Let N be the waiting time from one rise (caused by S, with complement X) to the next, with S₁,S₂ the next two sets, which are independent and uniform.
- N=1 iff S₁ ⊆ S, that is S₁=S: probability q.
- If N>1, the counters at the maximum after S₁ lie inside S∪S₁, so N=2 requires S₂ ⊆ S∪S₁, that is X₂ ⊇ X∩X₁. If X∩X₁=∅ (probability 1−p) this always holds. Otherwise it forces X₂ to contain a given counter, which has probability s/m.

So P(N≤2) ≤ q + (1−p) + p·s/m. With N′ = min(N,3), E[N′ | past] = 1+P(N≥2)+P(N≥3) ≥ 1+(1−q)+(p(1−s/m)−q) = μ. Let K = M(t), the number of rises up to step t ≥ 1. K is the first i with N₁+…+N_i > t−1, a bounded stopping time. So N₁+…+N_{K−1} ≤ t−1 and N′₁+…+N′_K ≤ t+2. Optional stopping gives μE[K] ≤ t+2. ∎

**The condition.** By (i) and (ii) the difference is at least (1−15p²)(t−2)/2 − (t+2)/μ, whose slope (1−15p²)/2 − 1/μ is positive iff μ(1−15p²)>2 (using 15p²<1). For fixed s ≥ 2 and m→∞, p = s²/m + O(m⁻²) and q ≤ 2/(m(m−1)), so μ(1−15p²) − 2 = s²/m + O(m⁻²) > 0 for large m. For s=2, (μ(1−15p²)−2)·m⁴(m−1)³ is a polynomial of degree at most 7 in m. All its forward differences at m=125 are nonnegative and its value there is positive (check C), so it is positive for all integers m≥125. ∎

For s=1, p=q=1/m and the condition never holds. This is consistent with the paper's Theorem 5.1 (rate 1/2).

## 3. d = m−2 and 10 ≤ m ≤ 124: exact finite computation
*Round robin.* The four 2-sets X_a,…,X_d form one of 321 labelled patterns on at most 8 counters. Counters in none of them always behave alike, so one representative suffices, and the pattern's dynamics do not depend on m (for m ≥ 9). For each pattern the program runs 40 rounds and then finds a block of 1, 2 or 3 rounds with increment vector D such that, at every step of the block, any two counters c,e with D_c≠D_e are strictly ordered in the direction of D_c−D_e. Counters with D_c=D_e keep their difference from block to block; the others only move further apart in the same order. The update rule uses only order comparisons, so all comparisons repeat in every later block, and by induction the increments are D forever. This gives the exact growth rate of each counter. Weighting by the number of placements of the pattern and averaging the minimum over Q gives the exact limit of E[e_i(t,r)]/t as a rational number.

*All-distinct stream.* From the first step on, the counters at the maximum include some whole hash set, so at most 2 counters are below it. The state is the pair of lags. Replacing a lag above 3 by 3 raises a counter. The update is monotone in the counter vector (the new value on S is max(y_c, 1+min_S y)), so the modified process dominates the original. Its maximum has an exact rational growth rate, found by solving a finite linear system, and that rate bounds limsup E[e\*(t)]/t from above.

For every m = 10,…,124 the first rational exceeds the second (check D; two implementations agree exactly). For example, m=10: 1730567/4100625 = 0.42203 against 0.42132; m=20: 0.47561 against 0.45619. With Theorem 2, for d=m−2 **and every m ≥ 10**, the round-robin stream exceeds the all-distinct stream by an amount that grows linearly in t.
