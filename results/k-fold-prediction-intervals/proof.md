# Fixed-K cross-conformal prediction and CV+: worst-case miscoverage is asymptotically below 2α

## 0. Setting and statement

Z_1,…,Z_n, Z = Z_{n+1} are i.i.d. from P, n = Km, K ≥ 2, and the folds S_1,…,S_K have size m each. T_k is the
training sample without S_k. An algorithm A maps a finite sample to a score function A(T)(·); A is *symmetric*: it does not depend
on the order of the points of T. (CV+ uses A(T)(x,y) = |y − μ_T(x)|.) For i ∈ S_k put R_i = A(T_k)(Z_i), and put
R^{(k)} = A(T_k)(Z). Let N_k = #{i ∈ S_k : R_i ≥ R^{(k)}}.

* *Cross-conformal* misses iff (1 + Σ_k N_k)/(n+1) ≤ α.
* *CV+* interval: from the ⌊α(n+1)⌋-th smallest of μ_{T_k(i)}(X) − R_i to the ⌈(1−α)(n+1)⌉-th smallest of μ_{T_k(i)}(X) + R_i.
  If Y lies outside, then R_i < R^{(k(i))} for at least (1−α)(n+1) indices i, so Σ N_k ≤ n − (1−α)(n+1) = α(n+1) − 1:
  cross-conformal misses too (Barber et al. 2021).

So it is enough to bound W(m) = sup_{P,A} P(Σ_k N_k ≤ α(n+1) − 1).

**Theorem.** Let c_K = 2 − 1/(18K²). For every ε > 0 with a := α + ε ≤ 1/2,

  W(m) ≤ c_K (α+ε) + 2K exp(−2mε²).  (0.1)

Hence, for 0 < α < 1/2, limsup_{m→∞} W(m) ≤ c_K α < 2α (take ε = m^{−1/3}). The same holds with c_3 = 3599339/1920000 < 1.8747 for K = 3 and
c_5 = 2526867/1280000 < 1.9742 for K = 5.

Credit: the reduction in Section 1 and the conditional-i.i.d. idea for K = 2 are routine or known (Athikam et al. 2026, Theorem 10). What is
new is the use of the *pairwise* conditional-i.i.d. structure for K ≥ 3 (Section 2) and the dual certificates (Sections 3–5).

## 1. From fold counts to uniform p-values

Given T_k, the scores of S_k are m i.i.d. draws from the law of R' = A(T_k)(Z'), Z' ~ P, and are independent of Z. By the
Dvoretzky–Kiefer–Wolfowitz–Massart inequality (applied to −R'), with probability at least 1 − 2e^{−2mε²},
P(R' ≥ r | T_k) ≤ N_k(r)/m + ε for all r at once, hence also at r = R^{(k)}. By a union bound, outside an event of probability at most
2K e^{−2mε²}, a miss implies

  (1/K) Σ_k P(R' ≥ R^{(k)} | T_k) ≤ (α(n+1) − 1)/n + ε ≤ α + ε = a.  (1.1)

Let U ~ Unif[0,1] be independent of everything, *one* variable shared by all folds, and define

  p_k = P(R' > r | T_k) + U·P(R' = r | T_k) at r = R^{(k)}.

Then p_k ≤ P(R' ≥ R^{(k)} | T_k), so (1.1) implies (1/K) Σ p_k ≤ a. Given T_k, p_k is exactly uniform on [0,1] (randomised probability integral transform). Therefore

  W(m) ≤ sup P( (1/K) Σ_k p_k ≤ a ) + 2K e^{−2mε²}.  (1.2)

## 2. Any two fold p-values are conditionally i.i.d.

Write p_k = h(Z, U; T_k); by symmetry of A, h does not depend on the order of T_k. Fix i ≠ j and let G consist of (Z, U) and the K − 2 folds other than
S_i, S_j; call those folds V. Then

  p_i = h(Z, U; S_j ∪ V), p_j = h(Z, U; S_i ∪ V).

Given G, S_i and S_j are i.i.d., so p_i and p_j are i.i.d. given G. Hence for every bounded f

  E[f(p_i) f(p_j)] = E[ (E[f(p_i) | G])² ] ≥ 0.  (2.1)

(G depends on the pair; the whole vector need not be conditionally i.i.d.)

## 3. Dual bound

**Lemma.** Let λ ≥ 0, let f be bounded and w ≥ 0 integrable on [0,∞), and suppose for all x_1,…,x_K ≥ 0

  1{Σ x_k ≤ K} + λ Σ_{i≠j} f(x_i) f(x_j) ≤ (1/K) Σ_k w(x_k).  (3.1)

Then P((1/K)Σ p_k ≤ a) ≤ a ∫_0^∞ w.

*Proof.* Put x_k = p_k/a and take expectations. By (2.1) for the function p ↦ f(p/a) the λ-term is ≥ 0. Since p_k is uniform,
E w(p_k/a) = a ∫_0^{1/a} w ≤ a ∫_0^∞ w. ∎

## 4. A certificate for every K

Let κ = 1/(3K), λ = κ/K², ℓ = 1/(K−1), and for x ≥ 0

* g(x) = (2 − x)_+,
* f(x) = 1 − x for x ≤ 2, and f(x) = −(1 − (x−2)/ℓ)_+ for x > 2 (so |f| ≤ 1, f = 0 for x ≥ 2+ℓ),
* w(x) = max(g(x), κ f(x)²) − (κ/K) f(x)².

w ≥ 0: w ≥ κf²(1 − 1/K).

Since λ Σ_{i≠j} f(x_i)f(x_j) = λ(Σf)² − λΣf² and λ Σ f² = (1/K) Σ (κ/K) f², condition (3.1) is equivalent to

  1{Σ x_k ≤ K} + λ (Σ_k f(x_k))² ≤ (1/K) Σ_k max(g(x_k), κ f(x_k)²).  (4.1)

**Case Σ x_k > K.** Cauchy–Schwarz: λ(Σf)² ≤ λKΣf² = (1/K)Σ κf² ≤ right side.

**Case Σ x_k ≤ K.** Let A = {k : x_k < 2}, B = {k : x_k ≥ 2}, b = |B|, D = Σ_B (x_k − 2) ≥ 0, and s = Σ_A (1 − x_k) − b.

1. Σ x_k ≤ K reads Σ_A(1 − x_k) ≥ Σ_B (x_k − 1) = b + D, so s ≥ D ≥ 0.
2. Σ g = Σ_A (2 − x_k) = (s + b) + (K − b) = K + s, so the right side of (4.1) is at least 1 + s/K.
3. For k ∈ B, f(x_k) = −1 + min(1, (x_k − 2)/ℓ). So Σ f = s + Σ_B min(1, (x_k−2)/ℓ), giving
   0 ≤ Σf ≤ s + D/ℓ ≤ s(1 + (K−1)) = Ks. Also Σf ≤ K because f ≤ 1.
4. Hence (Σf)² ≤ K·Ks, and λ(Σf)² ≤ κs ≤ s/K. With 2., (4.1) holds. ∎

**Integral.** On [0,2] put e = 2 − x: max(g, κf²) = g + (κ(1−e)² − e)_+ ≤ g + (κ − e)_+, because (1−e)² ≤ 1. Thus ∫_0^2 max(g,κf²) ≤ 2 + κ²/2. On [2, 2+ℓ] it is
κf², with integral κℓ/3. Also ∫f² = 2/3 + ℓ/3. So

  ∫w ≤ 2 + κ²/2 + κℓ/3 − (κ/K)(2/3 + ℓ/3) = 2 + κ²/2 + (κ/3)(ℓ(K−1)/K) − 2κ/(3K)
   = 2 + κ²/2 − κ/(3K) = 2 + 1/(18K²) − 1/(9K²) = 2 − 1/(18K²),

using ℓ(K−1) = 1. With the Lemma and (1.2) this proves (0.1). ∎

## 5. Better constants for K = 3 and K = 5

Take f and w constant on cells [j/d, (j+1)/d), j = 0,…,q−1, and zero from q/d on. The file `cv_certificates.json` gives integers f_j, w_j with scales N, M
(d = 96, q = 288 for K = 3; d = 64, q = 192 for K = 5). With F_j = f_j/N, w_j/M in place of w_j, and λ = 1/(K(K−1)), (3.1) follows from

* (a) w_j ≥ F_j² for all j. Then, when the indicator is 0, Σ_{i≠j}F F = (ΣF)² − ΣF² ≤ (K−1)ΣF², so the left side of (3.1) is ≤ (1/K)ΣF² ≤ (1/K)Σw.
* (b) 1 + [(ΣF)² − ΣF²]/(K(K−1)) ≤ (1/K)Σw for every K-tuple of cell indices with sum ≤ Kd, where index q stands for "x ≥ q/d"
  (F = w = 0). This covers Σ x_k ≤ K, because the cell index of x (capped at q) is at most d·x.

(a) and (b) are finitely many integer inequalities. `verify.py` checks all of them: for (b) by an exact dynamic programme over (index sum, ΣF), and for K = 3 again by
listing all triples. The constant is Σ_j w_j/(M d): 3599339/1920000 and 2526867/1280000.

## 6. What is not shown

* The exact limit for K ≥ 3. The bound uses only pairwise information, so it need not be sharp. Known lower bounds (Athikam et al., Prop. 12 and Table 2): 1.427α for K = 3, α ≤ 1/3; 1.519α for K = 5.
* The i.i.d. assumption is used in Sections 1 and 2; order-invariance and equal fold sizes in Section 2. Exchangeable non-i.i.d. data and unequal folds are not covered.
* (0.1) is weak at ordinary sizes. Optimised over ε, it falls below 2α at α = 0.1 only for m ≈ 1.1·10⁵ (K = 3), 3.6·10⁶ (K = 5), 1.1·10¹⁰ (K = 10);
  at α = 0.2 for m ≈ 2.6·10⁴, 8.5·10⁵, 2.7·10⁹.
