# Proofs

## 0. Setting
Units 1..N. A particle entering unit i goes to destination c_i with probability P = p (concentrate outlet) and t_i with probability q = 1−p (tailings outlet); destinations are units or the products C, T. The circuit is fed at one unit f. Assume 0 < p < 1 and that from every unit that receives material a product can be reached (otherwise material accumulates); units receiving nothing are deleted. Let h_i be the probability of ending in C from unit i, h_C = 1, h_T = 0, R = h_f. Recycle = a directed cycle in the unit graph. S = dR/dp at a p with R = 1/2. L = d logit R / d logit p at that p. Since d logit R = dR/(R(1−R)) and d logit p = dp/(pq), **L = 4pq·S**.
Swapping C with T and the two outlets of every unit replaces p by 1−p and R by 1−R and keeps S and L.

## 1. No recycle: S ≤ N·2^(1/N)/2, attained
With no recycle a particle visits each unit at most once. Give each unit one independent coin, heads (concentrate) with probability p; x in {0,1}^N, K = number of heads, binomial(N,p). The particle's end is a function of x, so R = E g(x), g in {0,1}. (If streams are split in fixed fractions, or feed is split among units, g(x) in [0,1] is the probability of C given the coins. It still does not depend on p, and everything below is unchanged.)
Differentiate R = Σ_x g(x) p^K q^(N−K): dR/dp = E[g(K/p − (N−K)/q)] = E[g(K−Np)]/(pq).   (1)
Let E g = 1/2 and, by the mirror symmetry, p ≥ 1/2. Write B = N·2^(1/N)/2. For N = 1, S ≤ 1/(2p) ≤ 1 = B by (a) below. Let N ≥ 2.

(a) p ≥ 2^(−1/N). As K ≤ N, E[g(K−Np)] ≤ Nq/2, so S ≤ N/(2p) ≤ B.

For the rest, E(K−Np) = 0 gives E[g(K−Np)] = E[(g−½)(K−Np)] ≤ ½E|K−Np|.   (2)

(b) 1−1/N ≤ p ≤ 2^(−1/N). Here Np ≥ N−1, so only K = N exceeds the mean and E|K−Np| = 2E(K−Np)^+ = 2Nq·p^N. By (1),(2) S ≤ N p^(N−1) ≤ N·2^(−(N−1)/N) = B.

(c) 1/2 ≤ p ≤ 1−1/N. By Cauchy–Schwarz E|K−Np| ≤ √(Npq), so S ≤ ½√(N/(pq)). On this range pq ≥ (1/N)(1−1/N) = (N−1)/N², so S ≤ (N/2)√(N/(N−1)). This is ≤ B iff N/(N−1) ≤ 4^(1/N), i.e. (1−1/N)^(−N) ≤ 4. The left side equals 4 at N = 2 and decreases in N (because (1−1/N)^N increases). True.

The ranges cover [1/2,1): (1−1/N)^N < 1/e < 1/2 gives 1−1/N < 2^(−1/N).
**Attained:** c_i = i+1, c_N = C, t_i = T gives R = p^N, R = 1/2 at p = 2^(−1/N), S = N p^(N−1) = N/(2p) = B. ∎

**Log-odds.** From (1),(2) and Cauchy–Schwarz, L = 4pqS ≤ 2√(Npq) ≤ √N. For the cleaner line L = 4pq·N/(2p) = 2N(1−2^(−1/N)) < 2 ln 2 = 1.386 (as 1−e^(−x) < x); at N = 2, L = 4−2√2 = 1.1716.
**At p = 1/2 instead.** R = p² has slope 1, and no 2-unit circuit without recycle exceeds 1 (enumeration). The 3-unit circuit 1:(2,3), 2:(C,3), 3:(C,T), each pair (concentrate, tailings), has R = p²+pq·p+q·p = p+p²q, slope 1+2pq−p² = 1.25 at p = 1/2.

## 2. Forest formula and L ≤ N
By the Markov chain tree (matrix-forest) theorem, R = A/(A+B), where A (B) sums over the choices of one outlet per unit that contain no cycle and take f to C (T), each choice weighted p^k q^(N−k), k = number of concentrate outlets chosen. So A = Σ a_k p^k q^(N−k) with integers a_k ≥ 0, and likewise B. With θ = logit p, d ln(p^k q^(N−k))/dθ = k − Np. Hence L = d ln(A/B)/dθ = E_A[k] − E_B[k] where E_A, E_B are weighted means. As 0 ≤ k ≤ N, **L ≤ N**.
**This bound is not new.** It also follows from the support bound of Owen and Horowitz (2023). Build a continuous-time Markov chain on the units and C, T: from unit i go to c_i at rate x = p/q and to t_i at rate 1, and from C and from T go to f at rate 1. The jumps out of unit i then have probabilities p and q. In each round trip from f the chain ends in C with probability R and in T with probability 1−R, and stays there for the same mean time, so the steady-state odds of C against T are R/(1−R). Only the N units have exit rates that depend on x, so the support bound gives d ln(R/(1−R))/d ln x = L ≤ N.

**Exact check for N ≤ 4** (`certify.py`). Divide A and B by q^N, so that they become polynomials in x = p/q with integer coefficients a_k, b_k ≥ 0, and let ' be d/dx. Since dx/dp = (1+x)², at a root of A = B
S = (1+x)²(A'−B')/(4A), L = x(A'−B')/A.   (2')
Number the units in order of first appearance from the feed, scanning the two outlets of each unit in turn; this lists every layout in which all N units receive material (layouts with idle units belong to smaller N). Layouts with A+B = 0 let material accumulate and are left out. If A = B identically, then R = 1/2 for every p and S = 0. Otherwise isolate every positive root of A−B in a rational interval [l,u]. All of A, B, A', B' have nonnegative coefficients and so increase with x, and at the root
S ≤ (1+u)²(A'(u)−B'(l))/(4A(l)) whenever S > 0.
In exact arithmetic the largest of these bounds is at most 1, 1.463526, 2 and 2.478518 for N = 1, 2, 3, 4. So S ≤ (N+1)/2 for N ≤ 4. ∎

## 3. Flow bound
Let v_i be the expected number of visits to i (feed to unit i per unit of circuit feed), T = Σ v_i, δ_i = h(c_i) − h(t_i). Differentiating h_i = p h(c_i) + q h(t_i) gives h_i' = δ_i + p h'(c_i) + q h'(t_i) with h' = 0 at products, so dR/dp = Σ v_i δ_i. The process h(position) is a bounded martingale from R to an end value in {0,1}, whose variance is R(1−R); its step from i is +qδ_i w.p. p and −pδ_i w.p. q, variance pqδ_i². Thus Σ v_i pq δ_i² = R(1−R). By Cauchy–Schwarz
(dR/dp)² ≤ T·Σ v_i δ_i² = T·R(1−R)/(pq). At R = 1/2: **S ≤ ½√(T/(pq))**, and S ≤ √T at p = 1/2.
Chain: N = 2n+1 units in line fed at the middle, p = 1/2: h is linear, all δ_i = 2/(N+1), so equality holds; S = (N+1)/2 and T = ((N+1)/2)². ∎

## 4. Exit strings
Levels 1..m, m = 2n+1, n ≥ 1, feed at level n+1; concentrate goes up a level, tailings down. Level m's concentrate goes to a string of g units: concentrate to the next string unit, the last to C, tailings of any back to level m. Mirror at the bottom: level 1's tailings enter a string of g units, tailings onward, the last to T, concentrate of any back to level 1. N = 2n+1+2g.
Ignoring visits to strings that return, level m exits to C with weight p^(g+1) against q for stepping down; level 1 exits to T with weight q^(g+1) against p for stepping up. Write D_0 = h(1), D_i = h(i+1)−h(i) (1 ≤ i < m), D_m = 1−h(m). Harmonicity: pD_1 = q^(g+1)D_0; D_i = rD_(i−1) for 1 < i < m, r = q/p; p^(g+1)D_m = qD_(m−1). So D_i = c·r^(i−1)D_0 with c = q^(g+1)/p, and D_m = (q/p^(g+1))·c·r^(m−2)·D_0 = r^(m+g)D_0. Therefore R = X/(X+Y),
X = 1 + cΣ_{i=0}^{n−1} r^i, Y = r^(m+g) + cΣ_{i=n}^{2n−1} r^i.
At p = 1/2, with ε = 2^(−g): c = ε, r = 1, X = Y = 1+εn, so R = 1/2. With θ = logit p: dr/dθ = −r, d ln q/dθ = −p = −½, d ln p/dθ = ½, so dc/dθ = −ε(g+2)/2. Then
X' = −ε[n(g+2)/2 + n(n−1)/2], Y' = −(m+g) − ε[n(g+2)/2 + n(3n−1)/2], and
**S = L = (X'−Y')/X = (2n+1+g+εn²)/(1+εn).**   (3)
* Beats n+1+g = (N+1)/2 iff n > εn(1+g), i.e. 2^g > g+1, i.e. g ≥ 2. With g = 2, n ≥ 1 this covers every odd N ≥ 7.
* With g = 3, S > n+4.5 iff 2n+4+n²/8 > (n+4.5)(1+n/8) iff 0.4375n > 0.5, true for n ≥ 2. Add one pass-through unit (both outlets to the old feed unit), which changes nothing: N = 2n+8 units, (N+1)/2 = n+4.5. This covers every even N ≥ 12.
* N = 5, 6, 8, 10: explicit circuits, units numbered from 0, each pair (concentrate, tailings). With A, B as in (2'), A−B changes sign between l and u, so it has a root there, and at that root L ≥ l(A'(l)−B'(u))/A(u). S is at least as large, since 4pq ≤ 1. All numbers are exact fractions and are recomputed by `certify.py`.

| N | circuit, feed | a_0..a_N | b_0..b_N | [l, u] | L is at least | (N+1)/2 |
|---|---|---|---|---|---|---|
| 5 | 1,2 3,0 0,4 C,0 2,T; feed 0 | 0 0 0 1 1 1 | 1 2 1 0 0 0 | [25743/23395, 49063/44588] | 3.0158 | 3 |
| 6 | 1,2 3,0 0,4 5,1 0,T C,1; feed 0 | 0 0 0 0 1 2 1 | 1 2 1 1 0 0 0 | [47699/44819, 56626/53207] | 3.5658 | 3.5 |
| 8 | 2,4 4,3 6,0 4,T 0,1 C,6 7,2 5,2; feed 0 | 0 0 0 0 0 1 1 2 1 | 1 3 2 1 1 0 0 0 0 | [68780/62401, 22481/20396] | 4.8060 | 4.5 |
| 10 | the construction above with four levels, g = 3, feed at the second level | 0 0 0 0 0 0 1 1 3 3 1 | 1 3 3 1 1 1 0 0 0 0 0 | [45604/44825, 47009/46206] | 6.1079 | 5.5 |

* Large N. For odd N take g = ceil(2 log2 N), n = (N−1)/2 − g, when n ≥ 1. Then ε ≤ 1/N² and S ≥ (2n+1+g)(1−εn) ≥ (N−g) − N·(N/2)/N² = N−g−½ ≥ N − 2log2 N − 1.5. For even N add a pass-through unit to N−1: S ≥ N − 2log2 N − 2.5. ∎

## 5. Raw S can grow exponentially
Feed string f_1..f_r (r ≥ 2): tailings of f_i to f_(i+1), of f_r to C; concentrate of every f_i to block 1. Blocks 1..r+1 of four units: concentrate along the block, the last back to f_1; tailings of any unit in block b to the start of block b+1, or to T from block r+1. N = r+4(r+1) = 5r+4.
From f_1: to C with probability q^r; otherwise to block 1. A block passes its particle on with probability 1−p^4 = qσ, σ = 1+p+p²+p³, else returns it to f_1. So R = q^r/(q^r + (1−q^r)(qσ)^(r+1)) = 1/(1+X), X = (1−q^r)·q·σ^(r+1).
X(0) = 0. At q_1 = 2·4^(−(r+1)) ≤ 1/32, σ/4 ≥ 1−1.5q (since p^j ≥ 1−jq), so X ≥ 2(1−q_1^r)(1−1.5(r+1)q_1) ≥ 2(1−1/1024)(1−9/64) > 1, because (r+1)4^(−(r+1)) decreases in r. So some q in (0,q_1) has X = 1, R = 1/2; take the smallest. There
S = −dR/dq = ¼[1/q + (r+1)σ'(q)/σ − r q^(r−1)/(1−q^r)].
1/q ≥ 4^(r+1)/2; |σ'| ≤ 1+2+3 = 6 and σ ≥ 4(1−1.5/32) > 3.8, so the second term exceeds −2(r+1); the third is > −1. Hence **S ≥ 4^r/2 − (2r+3)/4**.
L = 4pqS = p[1 + (r+1)qσ'/σ − r q^r/(1−q^r)] < 1, and it tends to 1 as r grows since (r+1)q → 0. ∎
