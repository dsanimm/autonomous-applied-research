# Setting

T = nm, n ≥ 4, m ≥ 1. Unit k is the periods (k−1)m+1,…,km. Coins c_1,…,c_{n−2} are independent and uniform on {+1,−1} (+1 = treatment). Units 1 and 2 get c_1, unit k gets c_{k−1} for 2 ≤ k ≤ n−1, and units n−1 and n get c_{n−2}. This is the design with randomisation points {1, 2m+1, 3m+1, …, (n−2)m+1}.

The outcome at time t depends only on the arms at t−m,…,t. Write y1_t and y0_t for the outcomes when these are all treatment or all control, with |y1_t|, |y0_t| ≤ B. The target is τ = (1/(T−m)) Σ_{t>m} (y1_t − y0_t). For t in unit k ≥ 2, the window t−m,…,t lies in units k−1 and k and meets both. So it is all one arm exactly when units k−1 and k share an arm.

# Estimator

Put N = n−1 and index the scored units 2,…,n by j = 1,…,N (unit j+1). Add independent fair coins c_{−1}, c_0, c_{n−1}, c_n. For j = 1,…,N let
- G_j = 1{c_{j−1} = c_j}, L_j = 1{c_{j−2} = c_{j−1}}, R_j = 1{c_{j+1} = c_j};
- φ_j = 4 c_j G_j [1 + e(1 − L_j − R_j)], with e = 1/3.

Let τ* = (1/(Nm)) Σ_j Σ_{t in unit j+1} φ_j Y_t, and let τ̂ = E[τ* | c_1,…,c_{n−2}, outcomes], the average over the four added coins.

**τ̂ is the rule in the claim.** φ_j is linear in L_j and R_j.
- For 2 ≤ j ≤ N−1, G_j uses real coins only. L_j involves an added coin only when j = 2, and R_j only when j = N−1. Averaging replaces that indicator by ½.
- For j = 1, unit 2 and the unit before it always share coin c_1. Averaging c_0 and c_{−1} gives E[G_1] = ½, with L_1 independent of G_1 and of mean ½. So the averaged weight is 2c_1[1 + e(1 − ½ − R_1)]. The case j = N is the mirror image.
- With e = 0 the weights are ±4 for pairs and ±2 for the two end units. That is Horvitz–Thompson.

**τ* uses only valid data.** φ_j ≠ 0 needs c_{j−1} = c_j. For 2 ≤ j ≤ N−1 this says units j and j+1 share an arm. For j = 1 and j = N they always do. So Y_t = y1_t if φ_j > 0 and Y_t = y0_t if φ_j < 0.

**Averaging cannot raise the mean squared error** (Jensen), and it keeps the mean. So it is enough to study τ*.

# Moments of φ

L_j, G_j, R_j and c_j are independent fair indicators or signs. Hence E[φ_j^+] = E[φ_j^−] = ½·½·4·E[1 + e(1−L−R)] = 1. So τ* is unbiased, and so is τ̂.

Let M_j = |φ_j| − 2, which has mean 0 because E|φ_j| = 2. Flipping every coin sends (φ, M) to (−φ, M), so Cov(φ_i, M_j) = 0 for all i, j. Put p = 1 − e/2 and q = 1 + e/2.

- **Lag 0.** E[φ²] = ½·16·E[(1 + e(1−L−R))²] = 8(1 + e²/2) = 8 + 4e².
- **Lag 1.** Both are nonzero with probability ¼, when c_{j−1} = c_j = c_{j+1}. Then R_j = L_{j+1} = 1, and the outer indicators are free with mean ½. So E[φφ'] = E|φφ'| = ¼·16p² = 4p².
- **Lag 2.** The pairs are (c_{j−1},c_j) and (c_{j+1},c_{j+2}), both equal with probability ¼.
  - If c_j = c_{j+1} (probability ½), then R_j = L_{j+2} = 1, the signs agree, and the mean product is 16p².
  - Otherwise R_j = L_{j+2} = 0, the signs differ, and the mean absolute product is 16q².
  - So E[φφ'] = 2(p² − q²) = −4e and E|φφ'| = 2(p² + q²) = 4 + e².
- **Lag 3.** The pairs are (c_{j−1},c_j) and (c_{j+2},c_{j+3}), with c_{j+1} between them. Both are equal with probability ¼.
  - If c_j = c_{j+2} (probability ½), then R_j and L_{j+3} are both 1 or both 0, equally likely, and the signs agree. The mean product is 8(p² + q²).
  - Otherwise exactly one of them is 1 and the signs differ. The mean absolute product is 16pq.
  - So E[φφ'] = p² + q² − 2pq = (q−p)² = e² and E|φφ'| = (p+q)² = 4.
- **Lag ≥ 4.** φ_j uses c_{j−2},…,c_{j+1} and φ_{j+4} uses c_{j+2},…,c_{j+5}, so they are independent.

With e = 1/3, multiplied by 9:

| lag | 0 | 1 | 2 | 3 | ≥4 |
|---|---|---|---|---|---|
| 9·Cov(φ,φ') | 76 | 25 | −12 | 1 | 0 |
| 9·Cov(M,M') | 40 | −11 | 1 | 0 | 0 |

# Upper bound

Let u_j = (1/(mB)) Σ_{t in unit j+1} (y1_t + y0_t)/2 and v_j = (1/(mB)) Σ_{t in unit j+1} (y1_t − y0_t)/2. Since |a+b|/2 + |a−b|/2 = max(|a|,|b|), we have |u_j| + |v_j| ≤ 1.

As φ^+ y1 − φ^− y0 = φ(y1+y0)/2 + |φ|(y1−y0)/2, the error is τ* − τ = (B/N) Σ_j (φ_j u_j + M_j v_j). The cross-covariances vanish, so 9N²·MSE(τ*)/B² = Q, where

Q = Σ_j [76u_j² + 40v_j²] + 50Σu_ju_{j+1} − 24Σu_ju_{j+2} + 2Σu_ju_{j+3} − 22Σv_jv_{j+1} + 2Σv_jv_{j+2},

and every sum runs over indices inside 1..N.

**Lemma.** Q ≤ 104N.

*Proof.* Q is a sum of variances, so it is a convex function of (u, v). Its maximum over the product of the sets |u_j| + |v_j| ≤ 1 is at a vertex. There each position is type U (u_j = ±1, v_j = 0) or type V (u_j = 0, v_j = ±1). Bound 104N − Q from below.

1. The squares leave 104 − 76 = 28 at each U and 104 − 40 = 64 at each V.
2. The terms 22v_jv_{j+1} − 2v_jv_{j+2} are at least −24. Charge them to position j, which must be V.
3. The term −2u_ju_{j+3} is at least −2. Charge it to position j, which must be U.
4. The term 24u_ju_{j+2} is nonzero only if both ends are U. If the middle is V, it is at least −24; charge it to the middle. If the middle is U, put a = u_ju_{j+1} and b = u_{j+1}u_{j+2}. Then u_ju_{j+2} = ab ≥ a + b − 1, because (1−a)(1−b) ≥ 0.

Each V keeps at least 64 − 24 − 24 = 16 ≥ 0. Each U keeps 26 before the terms in a and b.

Take a maximal run of ℓ consecutive U positions. It has P = ℓ−1 adjacent pairs and S = max(ℓ−2, 0) triples. An adjacent pair with product x that lies in t ≤ 2 triples contributes (−50 + 24t)x ≥ −50 + 24t, since −50 + 24t < 0 and x ≤ 1. The t's sum to 2S. So the run contributes at least 26ℓ − 24S − 50P + 48S = 26ℓ + 24S − 50P. This equals 26 when ℓ = 1, and 26ℓ + 24(ℓ−2) − 50(ℓ−1) = 2 when ℓ ≥ 2. Both are positive, so 104N − Q ≥ 0. ∎

Hence MSE(τ̂) ≤ MSE(τ*) ≤ (104/9)B²/N, where N = n−1.

**Sharpness.** For y1 = y0 = B, u ≡ 1 and v ≡ 0, so Q = 76N + 50(N−1) − 24(N−2) + 2(N−3) = 104N − 8 for N ≥ 3. τ̂ and τ* differ only through the terms j ≤ 2 and j ≥ N−1, which are bounded, so √N times their difference tends to 0 in mean square. So N·MSE(τ̂)/B² → 104/9.

# Horvitz–Thompson: worst case 16(n−2)B²/(n−1)²

Let ψ_j be the Horvitz–Thompson weights: ±4 on equal pairs for 2 ≤ j ≤ N−1, and ±2 always for j = 1, N. The variance is 4 at the ends and 8 elsewhere. The lag-1 covariance is 4: at an end, ½·2·4 = 4; inside, ¼·16 = 4. At lags ≥ 2 the covariance is 0. |ψ_j| − 2 has variance 0 at the ends and 4 elsewhere, and is uncorrelated across j, because the indicators 1{c_{j−1} = c_j} are independent.

So N²·MSE/B² = Σ_j var_j u_j² + 8Σ_{j<N} u_ju_{j+1} + 4Σ_{1<j<N} v_j² ≤ 4 + 4 + 8(N−2) + 8(N−1) = 16(N−1), with equality at u ≡ 1. Since N − 1 = n − 2, this is 16(n−2)/(n−1)².

# Hájek: worst-case constant at least 16

Let A_j and C_j be the Horvitz–Thompson indicators divided by their probabilities, for treatment and control. The Hájek estimate is ΣA_jȲ_j/ΣA_j − ΣC_jȲ_j/ΣC_j, where Ȳ_j is the unit mean; put it equal to 0 if either denominator is 0. Among ⌊(N−1)/2⌋ disjoint pairs of real coins each arm is observed with probability 1/4 independently, so that event has probability at most 2(3/4)^⌊(N−1)/2⌋ → 0. Take N even (for odd N put one 0 in the middle) and y1 = y0 = B·s_j, with s_j = +1 in the first half and −1 in the second. Then τ = 0 and Σs_j = 0.

Each of ΣA_js_j and ΣC_js_j has mean 0 and variance O(N), and ΣA_j/N and ΣC_j/N tend to 1 in probability. So √N·τ̂_Hájek = (B/√N)Σ(A_j − C_j)s_j + o_p(1) = (B/√N)Σψ_js_j + o_p(1).

The ψ_j s_j are bounded and 1-dependent, with total variance 8N + 8N + O(1) = 16N + O(1); only the one product across the sign change differs. The central limit theorem for m-dependent variables gives a N(0, 16B²) limit. Applying weak convergence to min(x², K) and then letting K → ∞ gives liminf N·MSE ≥ 16B². ∎
