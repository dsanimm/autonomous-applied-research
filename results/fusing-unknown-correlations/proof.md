# Proof

## 0. Setting
State x in R^n (n >= 1). N >= 2 estimates z_i = H_i x + e_i, E e_i = 0, cov(e_i) = P_i, known and positive definite; cross-covariances completely unknown. H = [H_1;...;H_N] has full column rank (H_i = I: full-state estimates). A joint covariance P is *admissible* if P >= 0 and its diagonal blocks are P_i.

A *conservative linear rule* is a pair (K,B), K = [K_1..K_N], KH = I, B >= K P K' for every admissible P (Loewner order).
Covariance intersection (CI): for w in the simplex (w_i >= 0, sum 1) with S(w) = sum w_i H_i'P_i^{-1}H_i invertible, bound P_CI(w) = S(w)^{-1}.

Constants: c_N = (N^2/2) sin^2(pi/(2N)), so c_2 = 1, c_3 = 9/8, c_4 = 4 - 2 sqrt 2 = 1.1716, increasing to pi^2/8 = 1.2337.
d_n = 1/(n k_n^2), k_n = E|u_1| for u uniform on the unit sphere of R^n: d_1 = 1, d_2 = pi^2/8, d_3 = 4/3, increasing to pi/2.

**Theorem.** Let C = 9/8 if N = 3 (any n); C = c_N if n = 2 (any N >= 2); C = d_n in every other case. For every conservative linear rule (K,B) there is w with P_CI(w) <= C B. Hence for every cost J that is nondecreasing in the Loewner order, inf_w J(P_CI(w)) <= inf_(K,B) J(C B).
**Sharpness.** For the trace, C cannot be lowered for N = 3 and any n >= 2, nor for n = 2 and any N; both hold already with full-state estimates H_i = I. For each n, d_n cannot be replaced by a smaller constant valid for all N.

## 1. Conservativeness as a scalar inequality (known)
Put A_i = K_i P_i K_i'. Then (K,B) is conservative iff
(1)  sum_i sqrt(v'A_i v) <= sqrt(v'Bv) for all v in R^n.
For admissible P, v'KPK'v is the variance of sum_i v'K_i e_i, whose terms have standard deviations sqrt(v'A_i v); so it is at most the square of the left side. Equality occurs for each fixed v: take e_i = P_i^{1/2} O_i g, g standard normal of dimension max n_i, O_i with orthonormal rows, chosen so that O_i'P_i^{1/2}K_i'v is a nonnegative multiple of one fixed unit vector.

## 2. An inequality for angles
**Lemma 1.** If a_j in [0, pi/2), sum_{j=1}^N a_j = pi/2, then G := (1/2)(sum tan a_j)(sum sin 2a_j) <= 2 c_N.

N = 2: G = (1/2)(2/sin 2a_1)(2 sin 2a_1) = 2 = 2c_2. Let N >= 3.
(i) *Boundary.* If a_1 = pi/2 - D with 0 < D < pi/4, the others sum to D, sum tan a_j <= cot D + tan D = 2/sin 2D and sum sin 2a_j <= sin 2D + 2D, so G <= 1 + 2D/sin 2D -> 2 as D -> 0. The other boundary, a_j = 0, belongs to the domain. Since 2c_N > 2, either sup G <= 2 < 2c_N (impossible, as equal angles give 2c_N) or sup G is attained in the domain.
(ii) *Pair move.* Replace a_i, a_k by m + e, m - e with m = (a_i + a_k)/2 fixed. Let s = sin 2m, c = cos 2m, X = cos 2e, T0 and S0 the sums of tan a_j and sin 2a_j over j not in {i,k}. As tan a_i + tan a_k = 2s/(X + c) and sin 2a_i + sin 2a_k = 2sX, differentiating gives
 dG/dX = s/(X+c)^2 * [ T0 (X+c)^2 + 2sc - S0 ],  X + c = 2 cos a_i cos a_k.
Also S0 = sum_j 2 tan a_j cos^2 a_j. So the bracket is
 sum_j 2 tan a_j (2 cos^2 a_i cos^2 a_k - cos^2 a_j) + 2sc.
(iii) *A maximiser has equal angles.* Suppose not.
Case A: all a_j <= pi/4. Let a_i be the largest, a_k the smallest; a_i > a_k. Then 2cos^2 a_i >= 1 and cos a_k >= cos a_j, so the sum is >= 0. Moreover a_i + a_k > 0, and a_i + a_k < pi/2 (otherwise all other angles are 0, so a_k = 0 and a_i = pi/2). So s, c > 0, dG/dX > 0, and moving the pair together increases G. Contradiction.
Case B: a_1 > pi/4. The others sum to less than pi/4. If they are not all equal, take a_i the largest and a_k the smallest among them; again 2cos^2 a_i >= 1, cos a_k >= cos a_j for every other j including j = 1, and s, c > 0: contradiction. If all equal b, then b > 0 (else a_1 = pi/2) and a_1 = pi/2 - (N-1)b. Take the pair (a_1, b), M = N - 2, y = 2b. Here cos^2 a_1 = sin^2((N-1)b), 2sc = sin 4m = sin(2Mb) = sin My, and the bracket equals
 2M tan b cos^2 b (2 sin^2((N-1)b) - 1) + sin My = sin My - M sin y cos((M+1)y).
Now sin My = sin y * sum_{k=0}^{M-1} cos((M-1-2k)y), every |M-1-2k| <= M-1, and (M+1)y = 2(N-1)b < pi/2, so sin My >= M sin y cos((M-1)y) > M sin y cos((M+1)y). The bracket is positive: contradiction.
At equal angles G = (N^2/2) tan(pi/2N) sin(pi/N) = N^2 sin^2(pi/2N) = 2c_N. QED

(For N = 3, G = 2(1 + sin a_1 sin a_2 sin a_3) <= 9/4.)

## 3. The planar inequality
**Proposition 2.** Let A_1..A_N, B be 2x2, positive semidefinite, satisfying (1). Then (sum_i sqrt(tr A_i))^2 <= c_N tr B.

Notation: e(f) = (cos f, sin f); for r in R^2, R(r) = [[r_1, r_2],[r_2, -r_1]]. For v = t e(f/2), v'R(r)v = t^2 r.e(f). Each PSD 2x2 matrix is (trace/2)(I + R(r)) with |r| <= 1. Write A_i = (l_i^2/2)(I + R(r_i)), l_i = sqrt(tr A_i) (r_i arbitrary if l_i = 0), and B = (T/2)(I + R(q)), T = tr B, |q| <= 1.

*Step A: N circle points whose hull contains all r_i.* Start from the list r_1..r_N. If a listed point p is not on the unit circle, pick another entry p' and replace p by the point where the ray from p' through p leaves the disc (any ray from p if p' = p). Then p lies on the segment from p' to its replacement, so the hull does not shrink. After at most N steps all are on the circle. If they all coincide (then all r_i equal that point), replace one of them by the antipode. Label them e(f_1),...,e(f_N), f_1 <= ... <= f_N < f_1 + 2pi, f_{N+1} := f_1 + 2pi. Not all are equal, so a_j := (f_{j+1} - f_j)/4 lies in [0, pi/2), and sum a_j = pi/2.

*Step B: test vectors.* Let v_j = e(f_j/2) for j = 1..N+1, so v_{N+1} = -v_1, and W_j = (v_{j+1} - v_j)/2. For each k,
 sum_j |W_j.v_k| >= 1.
Indeed v_k, v_{k+1}, ..., v_{N+1} = -v_1, -v_2, ..., -v_k is a path from v_k to -v_k whose steps are +-2W_j, each j once; so 2 sum_j |W_j.v_k| >= |v_k.(-v_k - v_k)| = 2.

*Step C: from circle points to all r_i.* F(r) := sum_j sqrt( W_j' (1/2)(I + R(r)) W_j ) is concave on the disc. At r = e(f_k), (1/2)(I + R(r)) = v_k v_k', so F >= 1 there; by concavity F >= 1 on the hull, hence F(r_i) >= 1. With (1) at v = W_j,
 sum_i l_i <= sum_i l_i F(r_i) = sum_j sum_i sqrt(W_j'A_iW_j) <= sum_j sqrt(W_j'BW_j).

*Step D: removing B's shape.* W_j has length sin a_j and direction angle (f_j + f_{j+1})/4 + pi/2, so W_j'BW_j = sin^2(a_j) (T/2)(1 - q.E_j), E_j = e((f_j + f_{j+1})/2). Since e(f_{j+1}) - e(f_j) = 2 sin(2a_j) * (E_j rotated by 90 degrees) and these differences sum to 0, sum_j sin(2a_j) E_j = 0. By Cauchy-Schwarz over the j with a_j > 0,
 (sum_j sin a_j sqrt(1 - q.E_j))^2 <= (sum_j sin^2 a_j / sin 2a_j) (sum_j sin 2a_j (1 - q.E_j)) = (1/2)(sum tan a_j)(sum sin 2a_j) <= 2c_N
by Lemma 1. So (sum l_i)^2 <= (T/2) 2c_N = c_N tr B. QED

## 4. Three estimates in any dimension
**Proposition 3.** If A_1, A_2, A_3, B are n x n PSD and satisfy (1), then (sum sqrt(tr A_i))^2 <= (9/8) tr B.
n = 1: (1) gives it with 1. n = 2: Proposition 2. Let n >= 3, l_i = sqrt(tr A_i), Q_i = A_i/l_i^2 (Q_i = I/n if l_i = 0). D_1 = Q_1 - Q_2 and D_2 = Q_1 - Q_3 have trace 0. Brickman's theorem (1961): for m >= 3 the set {(g'D_1g, g'D_2g): |g| = 1, g in R^m} is convex. It contains the average of its points over an orthonormal basis, which is (0,0). So there is a unit g with g'Q_1g = g'Q_2g = g'Q_3g =: t_g. On the orthogonal complement of g the compressed D_1, D_2 again have trace 0; repeat until a 2-dimensional subspace V is left, on which the compressed Q_i have a common trace t_V. Then t_V + sum_g t_g = 1.
For each removed g, (1) gives (sum l_i)^2 t_g <= g'Bg. On V, Proposition 2 with N = 3 gives (sum l_i)^2 t_V <= (9/8) tr(B|V). Add: (sum l_i)^2 <= (9/8) tr B. QED

## 5. Any N and n
**Proposition 4 (routine).** Under (1), (sum sqrt(tr A_i))^2 <= d_n tr B.
Let u be uniform on the unit sphere. With A_i = l_i^2 sum_k t_k v_k v_k' (v_k orthonormal, sum_k t_k = 1), concavity of the square root gives sqrt(u'A_iu) >= l_i sum_k t_k |u.v_k|, so E sqrt(u'A_iu) >= l_i k_n. Hence tr B/n = E u'Bu >= E(sum_i sqrt(u'A_iu))^2 >= (sum_i E sqrt(u'A_iu))^2 >= k_n^2 (sum l_i)^2. QED

## 6. From traces to the matrix inequality
Let (K,B) be conservative. KH = I forces K to have full row rank, so B >= K diag(P_i) K' > 0. For any PSD S, the matrices S^{1/2}A_iS^{1/2}, S^{1/2}BS^{1/2} also satisfy (1), so Propositions 2-4 give
(2)  (sum_i sqrt(tr A_iS))^2 <= C tr(BS) for all S >= 0.
For 0 < h < 1/N let D_h = {w in simplex, w_i >= h}, and f(w,S) = sum_i tr(A_iS)/w_i on D_h x {S >= 0, tr BS = 1}: both sets convex and compact, f continuous, convex in w, linear in S. By the minimax theorem
 min_w max_S f = max_S min_w f.
For fixed S the minimum over the whole simplex is (sum sqrt(tr A_iS))^2 <= C (Cauchy-Schwarz); mixing the minimiser w* as (1 - Nh)w* + h (1,...,1) in D_h gives min_{D_h} f <= C/(1 - Nh). So some w^h in D_h has sum_i A_i/w^h_i <= (C/(1 - Nh)) B. Let h -> 0 along a convergent subsequence w^h -> w. From A_i <= w^h_i (C/(1-Nh)) B, A_i = 0 whenever w_i = 0, and
(3)  sum_{i: w_i > 0} A_i/w_i <= C B.
If w_i = 0 then K_iP_iK_i' = 0, so K_i = 0. Therefore the remaining K_i satisfy sum K_iH_i = I, S(w) is invertible, and the left side of (3) is the error covariance of this unbiased rule for uncorrelated errors with covariances P_i/w_i. The best unbiased linear rule for that problem has covariance S(w)^{-1} = P_CI(w) (Gauss-Markov). So P_CI(w) <= C B. The statement on J follows by monotonicity. QED

## 7. Sharpness
*n = 2.* u_i = e(pi (i-1)/N), i = 1..N, N >= 3 (for N = 2 the constant is 1 and nothing is needed). sum u_iu_i' = (N/2) I.
Full-state estimates H_i = I, P_i = u_iu_i' + M(I - u_iu_i'), M >= 1. Every CI bound has tr P_CI(w) >= 4/tr S(w) = 4/(1 + 1/M).
The rule K_i = (2/N)u_iu_i' satisfies sum K_i = I, and A_i = (4/N^2) u_iu_i' for every M. The maximum over unit v of sum|v.u_i| is 1/sin(pi/2N) (the sum is the support function of a regular 2N-gon with side 2, whose circumradius is this). So B = (4/N^2)/sin^2(pi/2N) I is conservative, with trace 8/(N^2 sin^2(pi/2N)) = 4/c_N. The trace ratio is therefore at least c_N/(1 + 1/M), which tends to c_N as M -> infinity. (With line measurements H_i = u_i', P_i = 1, the ratio is exactly c_N.)
*N = 3, n > 2.* Append n - 2 states, each estimated with variance h by all three sources, uncorrelated within each source. Then tr P_CI >= 4/(1 + 1/M). Use K_i = diag((2/3)u_iu_i', I/3). By sqrt(a^2 + b^2) <= a + b the left side of (1), at v = (y,z), is at most (4/3)|y| + sqrt(h)|z|, so B = diag((1+r)(16/9)I, (1 + 1/r) h I) is conservative for all r > 0. Let h -> 0, then r -> 0, M -> infinity: the ratio tends to 9/8.
*d_n.* Take H_i = u_i', P_i = 1, u_i well distributed on the sphere so that (n/N) sum u_iu_i' -> I and (1/N) sum|v.u_i| -> k_n uniformly in unit v as N -> infinity. Then tr P_CI(w) >= n^2 for all w, while K_i = (1/N) G^{-1}u_i with G = (1/N) sum u_iu_i' -> I/n allows a bound with trace tending to n * n^2 k_n^2. The ratio tends to 1/(n k_n^2) = d_n.

## 8. Remarks
*Split CI.* If e_i = e_i^d + e_i^s with cov(e_i^d) = P_i^d > 0 (unknown cross-correlation), cov(e_i^s) = P_i^s, the e_i^s mutually uncorrelated and uncorrelated with the e^d, conservativeness reads B - D >= K P^d K' for all admissible P^d, D = sum K_iP_i^sK_i'. Section 6 applied to B - D (on its range, which contains the ranges of K_iP_i^dK_i'; it is all of R^n since K has full row rank) gives D + sum A_i/w_i <= D + C(B - D) <= C B. So split CI has the same constants.

(At the same weights Gauss-Markov with the block covariances P_i^d/w_i + P_i^s, w_i > 0, gives the usual split-CI bound; referee_report.md, item 6.)

*Finite elongation.* For the three planar full-state estimates of Section 7 the best trace ratio is (3M+1)^2/(8M(M+1)), reached by K_i = a u_iu_i' + b(I - u_iu_i') with a = (2/3)(3M-1)/(3M+1), b = 4/(3(3M+1)): 1.1213 at M = 100, 1.0563 at M = 4, 16/15 at M = 5 (Ajgl and Straka 2018, Section 3.2). Derivation: referee_report.md, item 8.

*What is not bounded.* B must dominate every admissible covariance. Bounding only the worst-case scalar tr(KPK') is a weaker demand. For three line sensors at 0, 60, 120 degrees with unit variance and K_i = (2/3)u_i (also the CI gain), CI reports trace 4, the best covariance bound has trace 32/9, but max_P tr(KPK') = (4/9)(3 + 3/2) = 2.
(After flipping the sign of u_2 all products u_i.u_j are -1/2, and a 3x3 correlation matrix has off-diagonal sum over i<j at least -3/2.)

*Credit.* Section 1 and the CI family are standard. The extremal example for N = 3 with line measurements is Section 3.1 of Ajgl and Straka (AMCS 28(3), 2018). Ben-Tal and Nemirovski (Lectures on Modern Convex Optimization, Prop. 3.7.5) prove the factor pi/2 per squared axis for the volume of the same ellipsoid family around a Minkowski sum; their proof gives C = pi/2 in (3). For rank-one A_i = a_i a_i' and N = 3 the bound (3) with C = 9/8 is known in dual form: put M_ij = a_i'B^{-1}a_j; (1) says s'Ms <= 1 for all sign vectors s, and the positive Grothendieck constant of order 3 (equal to 9/8: Laurent and Poljak, Linear Algebra Appl. 223/224, 1995, Prop. 4.2; Galli and Letchford, Oper. Res. Lett. 38, 2010, Table 2; Gupta, Mal, Misra and Ray, arXiv:2607.08441v2, Theorem 2.24) with semidefinite duality gives a diagonal D >= M with tr D <= 9/8, which is (3). For A_i of higher rank a short extra step is enough: apply the rank-one trace inequality to the three half-chords of Section 3, whose zonotope is the hull of the points +-v_j (referee_report.md, item 6a). For n = 2 and every N the perimeter estimate of Sections 2-3 also follows from Theorem 1 of Bozin and Melentijevic, arXiv:2609.07864 (September 2026; referee_report.md, item 6b). The angle lemma is an independent elementary proof. Section 1 is Theorem 6 of Ajgl and Straka (2017) and Lemma 3 of Ajgl and Straka (2018). d_n has the same formula as the matrix-size-dependent constant in Theorem 2 of Briet, de Oliveira Filho and Vallentin (arXiv:0910.5765), the case of rank-one A_i.
