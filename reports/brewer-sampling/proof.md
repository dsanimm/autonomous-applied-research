# Proofs

## 0. Setting
Units 1..N, probabilities π_k ∈ (0,1), Σπ_k = n, 1 ≤ n ≤ N−1. I_k is the inclusion indicator.
Brewer's method (Chauvet–Gerber, Algorithm 5): with m draws left and current probabilities p_k (sum m) on the remaining units, draw j with probability proportional to

  w_k = p_k (m − p_k)/(1 − p_k)  (for m = 1 this is p_k),

then replace p_k by (m−1)p_k/(m − p_j) for the others.
(F1) p_k stays in (0,1) while m−1 ≥ 1: m − p_j > m−1, so (m−1)p_k/(m−p_j) < p_k < 1. Hence every remaining unit has positive weight at every draw.
(F2) P(k ∈ sample) = π_k (Brewer 1975; checked exactly for the examples).
(F3) Since E I_k = π_k,  Cov(I_i,I_j) = Cov(1−I_i,1−I_j) = P(neither i nor j) − (1−π_i)(1−π_j).
Negative association (NA): Cov(f(I_A), g(I_B)) ≤ 0 for disjoint A, B and non-decreasing f, g. A positive pair covariance violates it.

## 1. The example n=3, N=5, π = (.99,.99,.34,.34,.34)
By (F3) we need P(neither 1 nor 2) = P(all three draws are small units) > 0.0001. In unnormalised form, with S the sum of the original π of the remaining units and m draws left, w_k = π_k(S−π_k)/(S−mπ_k) up to a common factor (substitute p_k = mπ_k/S).
- Draw 1, S=3, m=3: large .99·2.01/.03 = 66.33 each; small .34·2.66/1.98 = .4567677 each. P(small) = 1.370303/(132.66+1.370303) = .0102238.
- Draw 2, S=2.66, m=2: large .99·1.67/.68 = 2.431324; small .34·2.32/1.98 = .398384 (two left). P(small) = .796768/5.659415 = .140786.
- Draw 3, S=2.32, m=1: P(small) = .34/2.32 = .146552.
Product = 2.1094·10⁻⁴; exactly 334084/1583765725. Subtracting 1/10000 gives Cov = 70282971/633506290000 > 0. ∎

## 2. Theorem 1
*For given 1 ≤ n ≤ N−1, Brewer's method is NA for every π ∈ (0,1)^N with sum n iff n ≤ 2 or N = n+1.*

**n = 1 or N = n+1.** If n=1 exactly one I_k is 1. Let f, g be non-decreasing on disjoint A, B; subtract constants so f(0)=g(0)=0. Then f,g ≥ 0, and fg = 0 because A and B cannot both contain the selected unit. Cov = −E f·E g ≤ 0. If N=n+1, exactly one J_k = 1−I_k is 1; −f(1−·) and −g(1−·) are non-decreasing in J and have the same covariance, so the first case applies.

**n = 2.** Draw i first with probability π_i(2−π_i)/((1−π_i)T), then j with probability π_j/(2−π_i). So for i≠j

  P({i,j}) = (1/T)[ a_i b_j + a_j b_i ],  a_k = π_k/(1−π_k), b_k = π_k.

The generating polynomial is G(z) = Σ_{i<j}P({i,j})z_iz_j = zᵀQz with Q = (1/2T)[abᵀ + baᵀ − 2 diag(a_kb_k)].
(i) Q has at most one positive eigenvalue: abᵀ+baᵀ has rank ≤ 2, and zᵀ(abᵀ+baᵀ)z = 2(aᵀz)(bᵀz) ≤ 0 on the hyperplane (a+b)ᵀz=0. Subtracting a positive semidefinite diagonal keeps Q negative semidefinite on that hyperplane.
(ii) G is real stable. Let u have all entries positive and v be real. uᵀQu > 0 as the entries of Q are ≥ 0 and not all 0. Write v = su + w with uᵀQw = 0. If wᵀQw > 0 then Q would be positive definite on span(u,w), contradicting (i). So wᵀQw ≤ 0, and the quadratic t ↦ G(v+tu) = (s+t)²uᵀQu + wᵀQw has only real roots. This is real stability.
So the design is strongly Rayleigh, and by Borcea, Brändén and Liggett (J. AMS 2009, arXiv 0707.2340, Theorem 4.9) it is CNA+, in particular NA.

**3 ≤ n ≤ N−2: a violation exists.** Let 0<ε<1/2, π_1=π_2=1−ε, and let the other N−2 units each have c_ε = (n−2+2ε)/(N−2). Since n−2+2ε < n ≤ N−2, c_ε < 1; and c_ε → c_0 = (n−2)/(N−2) ∈ (0,1).
- First draw. A small unit has weight c_ε(n−c_ε)/(1−c_ε) ≥ c_0(n−1) > 0. The total weight is at most 2n/ε + (N−2)n/(1−c_ε) ≤ C/ε for small ε (C depends on n,N only). So the first unit is small with probability ≥ κε, κ>0.
- Given that, the new probabilities are (n−1)(1−ε)/(n−c_ε) for units 1, 2 and (n−1)c_ε/(n−c_ε) for the N−3 other small units. As ε→0 they converge to (n−1)/(n−c_0) and (n−1)c_0/(n−c_0), both in (0,1). By (F1) at the limit point, every ordered choice of n−1 distinct small units has positive probability there. At least one exists, as N−3 ≥ n−1. The probabilities are continuous at that point, so the chance that the remaining n−1 draws are all small is ≥ δ>0 for small ε.
Hence P(neither 1 nor 2) ≥ κδε > ε² = (1−π_1)(1−π_2) for small ε, and Cov(I_1,I_2) > 0 by (F3). ∎
(n=2 escapes because c_0 = 0; N=n+1 because N−3 < n−1.)

## 3. Theorem 2: two units among many tiny ones
Units 1, 2 have probabilities a, b ∈ (0,1); K other units each have c=(n−a−b)/K. Fix n ≥ 3 and let K→∞.

**Limit formula.** P(neither) → P_0(n;a,b) = Π_{m=1}^n [1−(a+b)/n]/[1+t_a(m)+t_b(m)], t_a(m) = a²(m−1)/(n(n−ma)).
Proof. If only small units were drawn so far, the original sum left is n−(n−m)c → n, so units 1, 2 have current probabilities p→ma/n, q→mb/n, and the small ones are O(1/K) with total → m−p−q. Their total weight → m(m−p−q). The total of all weights → m(m−p−q) + p(m−p)/(1−p) + q(m−q)/(1−q) = m² + (m−1)p²/(1−p) + (m−1)q²/(1−q), using p(m−p)/(1−p) − mp = (m−1)p²/(1−p). Divide by m². There are n factors, so the product converges. ∎
With b=0 the factor is (1−a/n)/(1+t_a(m)) = (n−ma)/(n+a−ma), because 1+t_a(m) = (n−a)(n+a−ma)/(n(n−ma)). The product telescopes to 1−a. (1)

**Large n.** n·ln[P_0/((1−a)(1−b))] → ab·J(a,b), J(a,b) = ab∫_0^1 x²/((1−ax)(1−bx)) dx − 1.
Proof. By (1), the logarithm is the sum over m of
 ln[(1−y−z)/((1−y)(1−z))] + ln[(1+s)(1+t)/(1+s+t)], y=a/n, z=b/n, s=t_a(m), t=t_b(m).
The first term is ln(1−yz/((1−y)(1−z))) = −ab/n² + O(n⁻³). The second is −ln(1−st/((1+s)(1+t))) = st + O(n⁻³), uniformly in m, as 0 ≤ s ≤ a²/(n(1−a)), and likewise t. Summing, Σ st = (1/n)·a²b²∫x²/((1−ax)(1−bx))dx + O(n⁻²) (Riemann sum, x=m/n). ∎

So if J(a,b)>0, then for all large n, and then all large K, the covariance is positive; if J(a,b)<0 it is negative.

**Equal units.** J(a,a)+1 = a²∫_0^1x²/(1−ax)²dx = (1/a)∫_0^a v²/(1−v)²dv = 1 + [a/(1−a)+2ln(1−a)]/a. This is increasing in a from 0 to ∞, so J(a,a) changes sign once, at the root a* = 0.71533… of a/(1−a) = −2ln(1−a).

**Unequal units.** For any a ∈ (0,1), J(a,b)→∞ as b→1, since ∫x²/((1−ax)(1−x))dx diverges. So a unit with any a is positively correlated with some unit of probability close enough to 1, for large n and K.
