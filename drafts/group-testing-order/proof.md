# Optimal nested group testing with free order: proof

## 0. Setting

Units 1..N are independent; unit i is good with probability q_i in (0,1), defective with p_i = 1-q_i. A test of a set is negative iff all its units are good. In a *nested procedure* the unclassified units are split into a binomial set B and a set D which is empty or known to contain a defective.

* If D is empty, some nonempty A in B is tested. Negative: A is classified good. Positive: D := A.
* If D is nonempty with |D| >= 2, a nonempty proper subset D1 is tested. Positive: D := D1 and D\D1 returns to B. Negative: D1 is classified good and D := D\D1.
* If |D| = 1, its unit is classified defective without a test and D becomes empty.

The choice of every set is free and may depend on all earlier results. By induction on the tests, what is known at any time is exactly "the classified units have their stated values, and D (if nonempty) contains a defective"; for after a positive test of D1 in D the event "D has a defective" is implied by "D1 has one". Hence units of B (including returned ones) are independent with their original probabilities (Sobel-Groll). There are finitely many such procedures on a finite set (each test strictly reduces the situation), so an optimum exists. E(S) is the least expected number of tests for a binomial set S; E(empty)=0, E({u})=1.

**Conditions.** Order the units so that q_1 >= q_2 >= ... >= q_N. Assume (when N >= 2)

* (C1) q_1 q_2 <= 1/2,
* (C2) q_{N-1}(1+q_N) >= 1.

Call them *strict* if both inequalities are strict. Equivalently, every two units with good-probabilities u >= v satisfy uv <= 1/2 and u(1+v) >= 1 (u is at least q_{N-1} and v at least q_N). So every subset inherits the conditions. If all p_i lie in [1-1/sqrt2, (3-sqrt5)/2], i.e. q_i in [(sqrt5-1)/2, 1/sqrt2], the conditions hold, and they are strict if all p_i lie in the open interval, because x(1+x)=1 at x=(sqrt5-1)/2.

"Pair (a,b)" with a *leading* means: test {a,b}; if negative both are good; if positive test a; if a is good, b is defective; if a is defective, b returns to the binomial set.

## Theorem 1

Under (C1),(C2), for every S with |S| >= 2 some optimal nested procedure tests a pair first. Under the strict conditions every optimal nested procedure tests a pair first, and after a positive result tests the unit with the larger q first (either one, if the two are equal).

Applied at every binomial state, this says: units are tested in pairs until at most one is left.

### Lemma 1 (first groups of three or more)
Under (C1), a nested procedure T whose first group A has k >= 3 units can be replaced by a nested procedure T' whose first group has k-1 units and whose expected cost is not larger; under strict (C1) it is smaller.

*Proof.* After A tests positive, T tests inside the contaminated set until it is a single unit. This is a binary tree whose leaves are the units of A. At a node D put D1 (positive) to the left and D\D1 (negative) to the right, and name the leaves u_1,...,u_k from left to right. Following the rules, leaf u_i is reached exactly when u_1..u_{i-1} are good and u_i is defective, and then the binomial set is (S\A) + {u_{i+1},...,u_k}. Let l_i >= 1 be the depth of u_i, w_i = q(u_1)...q(u_{i-1}) p(u_i), and Q = q(u_1)...q(u_k).

T' first tests A' = {u_1..u_{k-1}}.
- Positive: use the tree of T with leaf u_k deleted (its sibling subtree moves up one level). When u_i is isolated the binomial set is (S\A)+{u_k}+{u_{i+1}..u_{k-1}}, the same as in T; continue as T.
- Negative: test u_k alone. The binomial set is then S\A; continue as T does after A was negative (u_k good), or after reaching leaf u_k (u_k defective).

T' is nested. The continuations agree for every state of the units, so only the initial tests differ. If u_i (i<k) is the first defective, T uses 1+l_i, and T' uses l_i if u_i lies in the sibling subtree of u_k and 1+l_i otherwise. If u_k is the only defective of A, T uses 1+l_k and T' uses 2. If A is clean, T uses 1 and T' uses 2. Therefore

cost(T) - cost(T') = sum of w_i over the sibling subtree of u_k + (l_k - 1) w_k - Q.

The leaf u_{k-1} is always in that sibling subtree.

*l_k >= 2.* The difference is at least w_{k-1}+w_k-Q = q(u_1)...q(u_{k-2}) [1 - 2 q(u_{k-1}) q(u_k)] >= 0 by (C1), strictly under strict (C1). (Here p'+q'p''-q'q'' = 1-2q'q''.)

*l_k = 1.* The sibling subtree is all of u_1..u_{k-1}, so the difference is 1 - q(u_1)...q(u_{k-1}) (1+q(u_k)) > 1 - (1/2)*2 = 0, using k-1 >= 2 and (C1). QED

### Lemma 2 (a single unit first is never needed)
Under (C1),(C2), let S be nonempty and u a unit outside S. Then some procedure for S+u that starts with a pair has cost at most 1+E(S), strictly smaller under the strict conditions.

### Proof of Theorem 1, first part, and Lemma 2
Induct on the size. Suppose Lemma 2 holds for |S| < m and the pair-first statement holds for sizes 2..m (nothing to assume if m = 1).

Lemma 2 for |S| = m. If S={v}: test the pair {u,v}, the better unit leading. The cost is 2 - uv + 1 - max(u,v) = 3 - max(1+min), which is at most 2 = 1+E(S) by (C2) (letters stand also for the q's). If m >= 2, let (a,b), a leading, be an optimal first step for S, so

E(S) = 2 - ab + a E(S-a-b) + (1-a) E(S-a).

Use the same first step on S+u: its cost is 2 - ab + a E(S-a-b+u) + (1-a) E(S-a+u). By the induction hypothesis E(S-a+u) <= 1+E(S-a), and E(S-a-b+u) <= 1+E(S-a-b) (an equality if S-a-b is empty). The cost is therefore at most 1+E(S). Since S-a is nonempty and 1-a > 0, it is strictly smaller under the strict conditions.

Pair-first for size m+1. By Lemma 1, applied repeatedly, some optimal procedure begins with one or two units. If it begins with a single unit u it costs 1+E(S-u), and Lemma 2 (with |S-u| = m) gives a pair-first procedure at least as cheap. Under the strict conditions both replacements are strict, so every optimal procedure begins with a pair. QED

### Lemma 3 (which unit of a contaminated pair to test)
No condition on the q's is needed. Let a,b be units with q_a > q_b and B a set of other units. After {a,b} is tested first and is positive, leading with a is strictly better than leading with b.

*Proof.* Write D_x = E(B+x) - E(B). The two costs are 2 - ab + E(B) + p_a D_b (a leads) and 2 - ab + E(B) + p_b D_a (b leads). So we need D_b/p_b < D_a/p_a where p_a < p_b.

Fix B and let h(p) = E(B+x) when x has defect probability p, 0 <= p <= 1. Each fixed procedure has an expected cost affine in p, so h is a minimum of finitely many affine functions and is concave. Moreover h(0) > E(B): take a procedure for B+x optimal at p=0, where x is surely good, and delete x from every group. A test of {x} alone is dropped (known negative). A test that after the deletion becomes a test of the whole contaminated set is dropped (known positive). What remains is a nested procedure for B, never using more tests. If all units of B are defective, then x, being good, was classified by a negative test of a group that contained x and no unit of B, i.e. of {x}; that test is dropped. This has positive probability (probability 1 if B is empty), so h(0) > E(B).

By concavity, for 0 < p < p', h(p) - E(B) >= (p/p')(h(p')-E(B)) + (1-p/p')(h(0)-E(B)) > (p/p')(h(p')-E(B)). Take p=p_a, p'=p_b. QED

Lemma 3 completes the proof of Theorem 1. QED

## Theorem 2 (explicit optimal order)

Assume (C1),(C2), N >= 3, and units numbered so that q_1 >= ... >= q_N.

(a) Testing the pair (i, N-1), with i leading, is an optimal first step for every i <= floor(N/2). In particular the following rule is optimal: *set the worst unit N aside; while other units remain, pair the best remaining unit with the worst remaining one other than N, test the better one first if the pair is positive, and continue with the units left; when one unit besides N is left pair it with N; if only N is left test it alone.*

(b) If the conditions are strict and the q_i are distinct, the pairs {i, N-1}, i <= floor(N/2), are the only optimal first groups.

For N=2 the only pair is (1,2).

**Notation.** W(S) = |S| - E(S). A procedure that starts with (a,b), a leading, and is then optimal has expected saving

[a,b]_S = a(1+b) - 1 + a W(S-a-b) + (1-a) W(S-a),

and W(S) is the largest [a,b]_S (Theorem 1). W is 0 on sets with at most one unit, and W({a,b}) = a+ab-1 if a >= b. By Lemma 2, W(S+u) >= W(S). "Strict case" refers to (b).

Induct on N. Assume the theorem for all smaller sizes >= 3. Subsets of S satisfy the conditions.

### Lemma 4
Let X be a set of fewer than N-1 units and let w >= z be two units not better than any unit of X, all in S. Then 0 <= W(X+w) - W(X+z) <= w - z, and the last inequality is strict if w > z.

*Proof.* If X is empty both values are 0. Otherwise run the rule of Theorem 2(a) on X+w and on X+z; it is optimal by induction. The last unit is set aside in both runs and used only at the end: as the second member of a final pair (x, last), which saves x(1+w)-1 or x(1+z)-1, or alone, which saves 0. The runs are otherwise identical. So the difference is (w-z) times the sum over x of P(final pair has leader x)*x, a number in [0,1) times (w-z). QED

### N = 3, q-values x >= y >= z
[x,y] - [x,z] = x(y-z), and [x,y] - [y,z] = (x-y) + x(y-z). (From [x,y]=2x+y+yz-xyz-2, [x,z]=x+xz-1+(1-x)(y+yz-1), [y,z]=y+yz-1+(1-y)(x+xz-1).) Leading with the worse unit is never better (Lemma 3). So (1,2) is optimal, uniquely in the strict case.

### N = 4, q-values x >= y >= w >= z
With W({a,b,c}) = 2a+b+bc-abc-2 for a >= b >= c:
- [x,w] = [y,w] = -3+2x+2y+w+wz-xy+xyz-ywz-xwz+xywz (symmetric in x,y); call it M.
- M - [x,y] = xz(y-w).
- M - [w,z] = (y-w)(1-x) + y(1-x)(w-z) + xz(y-w).
- M - [x,z] = x{(w-z) - (W({y,w})-W({y,z}))} = x(1-y)(w-z), and likewise M - [y,z] = y(1-x)(w-z).
All are nonnegative, and positive in the strict case. With Lemma 3 this proves N=4.

### N >= 5
Write w, z for units N-1, N. By Lemma 3 we need only consider pairs (a,b) in which a is the better unit (a<b as numbers), and in the strict case the other lead is strictly worse. Let M = [1,w]. We show:

**Step 1: [i,w] = M for i <= floor(N/2).** Let i, k be two different such units and v = N-2; v is neither i nor k as floor(N/2) < N-2. Start with (i,w). If i is good, S-i-w has N-2 >= 3 units and second worst unit v; k has rank at most floor(N/2)-1 = floor((N-2)/2) in it (if k<i then k <= i-1; if k>i one better unit was removed). So (k,v) is an optimal next step. If i is defective, S-i has N-1 units and second worst unit w, and k has rank at most floor((N-1)/2) for the same reason, so (k,w) is an optimal next step. After these two rounds the remaining set is
S-i-k-w-v if both are good; S-i-k-w if exactly one is good; S-i-k if both are defective,
and the expected saving of the two rounds is i(1+w)-1 + i[k(1+v)-1] + (1-i)[k(1+w)-1] = (i+k)(1+w) + ik(v-w) - 2. Everything is symmetric in i and k, so [i,w]=[k,w].

**Step 2: [a,w] <= M for floor(N/2) < a <= N-2.** Let v' be N-2 if a is not N-2, and N-3 if a = N-2. Then v' is the second worst unit of S-a-w, v' is not 1, and (1,v') is an optimal first step there; (1,w) is one for S-a. So [a,w] is the value of: (a,w), then (1,v') or (1,w). By the computation of Step 1 (which uses only that the two followers v', w are common) this equals the value of: (1,w); if 1 is good, (a,v') with a leading on S-1-w; if 1 is defective, (a,w) on S-1. This is a procedure starting with (1,w), so its value is at most M.
Strict case: on S-1-w (N-2 >= 3 units) the step (a,v') is not optimal. If a = N-2, the worse unit leads. If a < N-2, then a has rank a-1 > floor((N-2)/2). So the inequality is strict.

**Step 3: [a,b] <= M for a < b <= N-2.** Let k be the smallest number other than a and b; k <= 3 <= N-2. S-a-b has N-2 >= 3 units, second worst unit w, best unit k, so (k,w) is an optimal first step there. In S-a, k has rank at most 2 <= floor((N-1)/2) and w is the second worst unit, so (k,w) is an optimal first step there too. So [a,b] is the value of (a,b) followed by (k,w) in both cases. The first round removes b iff a is good, and the second removes w iff k is good; savings and remaining sets are the same if (k,w) is done first and then (a,b) in both cases. Hence [a,b] <= [k,w] <= M by Steps 1 and 2. Strict case: (a,b) is not an optimal first step in S-k (N-1 >= 4 units, second worst unit w), so the inequality is strict.

**Step 4: [a,z] <= [a,w] <= M for a <= N-2.** With X = S-a-w-z,
[a,w] - [a,z] = a{(w-z) - (W(X+w) - W(X+z))} >= 0 by Lemma 4, strictly if w > z.

**Step 5: [w,z] <= M.** Let x = unit 1, v = unit N-2, u = unit N-3 (u is not x, since N >= 5), R = S - {x,u,v,w,z}. In S-w-z = R+x+u+v an optimal step is (x,u); in S-w = R+x+u+v+z an optimal step is (x,v). Hence

[w,z] = w(1+z)-1 + w{x(1+u)-1 + xW(R+v) + (1-x)W(R+u+v)} + (1-w){x(1+v)-1 + xW(R+u+z) + (1-x)W(R+u+v+z)}.

Compare with starting with (x,w); if x is good continuing optimally, and if x is defective doing (w,z):

M >= x(1+w)-1 + xW(R+u+v+z) + (1-x){w(1+z)-1 + wW(R+u+v) + (1-w)W(R+u+v+z)}.

Subtracting, M - [w,z] >= x H(w), where

H(t) = 1 - tz - tu - (1-t)v + W(R+u+v+z) - tW(R+v) - (1-t)W(R+u+z).

H is affine in t (sets and u,v,z fixed). H(0) = 1-v + W(R+u+v+z) - W(R+u+z) >= 1-v > 0 by monotonicity. For t = v, use the possible first step (v,u), v leading, on R+u+v+z:
W(R+u+v+z) >= v(1+u)-1 + vW(R+z) + (1-v)W(R+u+z), which gives
H(v) >= v{(v-z) - (W(R+v) - W(R+z))} >= 0 by Lemma 4.
Since 0 < w <= v, H(w) >= (1-w/v)H(0) + (w/v)H(v) >= 0, strictly if w < v.

All pairs (a,b) with a<b are covered: b = N-1 (Steps 1, 2), b <= N-2 (Step 3), b = N (Steps 4, 5). QED

**Cost.** For the rule the state is {i,...,j,N}. Writing T(i,j) for its expected number of tests, T = 1 if the block i..j is empty, T(i,i) = 3 - q_i - q_i q_N, and for i<j

T(i,j) = 2 - q_i q_j + q_i T(i+1,j-1) + (1-q_i) T(i+1,j).

So E(S) = T(1,N-1) takes O(N^2) arithmetic operations.

## Theorem 3 (fixed lists)

In the generalized pairwise testing algorithm (GPTA) as defined by Malinovsky (2020) the units stand in a list; the first two are tested, the better one leads, and a surviving unit goes back to the front of the list. Assume strict conditions and distinct q_i. If N <= 6, some list makes the GPTA an optimal nested procedure. If N >= 7, none does. (That the GPTA with the best list can fail, at one instance with seven units and two different probabilities, was already known: Zenodo 24582031, November 2026.)

*Proof.* All test results have positive probability, so a list is optimal iff each pair it reaches is an optimal first pair for the units then left, as described in Theorem 2(b).

N <= 6: lists (1,2), (1,2,3), (1,3,2,4), (1,4,2,3,5), (1,5,2,4,3,6). For the last: {1,5}; if 1 is good, the list (2,4,3,6) is the four-unit list for the units left. If 1 is defective, (5,2,4,3,6): the pair {2,5} has the best and the second worst of 2..6. If then 2 is good, (4,3,6): the pair {3,4}, correct for three units. If 2 is defective, (5,4,3,6): the pair {4,5}, ranks 2 and 3 of {3,4,5,6}, allowed since 2 <= floor(4/2); next (3,6), or (5,3,6) with pair {3,5}, correct. For (1,4,2,3,5): 1 good leaves (2,3,5), pair {2,3}, correct; 1 defective leaves (4,2,3,5), pair {2,4}, correct, and then (3,5), or (4,3,5) with pair {3,4}, correct. For (1,3,2,4): (2,4), or (3,2,4) with pair {2,3}, correct. For three units (1,2,3): then (3) or (2,3). Two- and one-unit states are automatic.

N >= 7: suppose a list L is optimal. Its first two units are i, w with i <= floor(N/2), w = N-1. Let v = N-2. If i is good, S-i-w (N-2 >= 5 units) is left with second worst unit v, and the next pair {L3,L4} must be {j,v} with j better than v. If i is defective, the next pair is {w,L3}, and L3 must have rank at most floor((N-1)/2) in S-i. Unit v has rank N-3 > floor((N-1)/2) there, as N > 5. So L3 = j and L4 = v. If i and then j (the better unit of {w,j}) are defective, the next pair is {w,v} in S-i-j, which has N-2 units and second worst unit w; v has rank N-4 there, and N-4 > floor((N-2)/2), as N > 6. So this pair is not optimal, a contradiction. QED

Remark. If a survivor goes to the end of the list instead, no list is optimal for any N >= 4 (same assumptions): L1,L2 are i,w; after i is defective the next pair L3,L4 does not contain w, although w is the second worst of the N-1 >= 3 units left.
