# Proofs

Contents. Part I: long-only portfolios of any number of assets (Theorems 1, 2). Part II: two assets with leverage and short sales (Theorem 3). Part III: several assets with borrowing or short-sale limits (Theorems 4–6). Part IV: power utility (Theorems 7, 8). Part V: fixed currency stakes (Theorem 9). Part VI: reversals when the growth asset has only small moves (Theorem 10). In Parts I–IV and VI holdings ride: weights drift between resets.

# Part I. Long-only background (no priority claim)

## Setting
Period i has a vector of gross returns R_i = (R_i^1,…,R_i^m) with entries ≥ 0. The vectors are independent and identically distributed over i; assets within a period may be dependent. For a finite set S of periods write R_S^a = ∏_{i∈S} R_i^a. A long-only buy-and-hold investor picks w in the simplex Δ and gets W = Σ_a w_a R_S^a. Let

G_n = max_{w∈Δ} E log Σ_a w_a R_{[n]}^a, g*_n = G_n / n.

Assume E log(1+Σ_a R_1^a) < ∞, and E log R_1^b > −∞ for at least one asset b (cash, R=1, qualifies). The original problem is m = 2 with assets cash and R = 1+X, X bounded, X ≥ −1, w = (1−K, K).

The maximum exists: log W ≤ Σ_i log(1+Σ_a R_i^a), which is integrable, so by Fatou the objective is upper semicontinuous on the compact set Δ. Also nE log R_1^b ≤ G_n < ∞.

**Theorem 1.** g*_{n+1} ≤ g*_n for every n ≥ 1.

**Theorem 2 (equality, one risky asset plus cash, R not constant).** Let K_n be an optimal fraction for n. If 0 < K_n < 1 then g*_{n+1} < g*_n. If K_n ∈ {0,1} then g*_N = g*_1 for all N.

## Lemma A (optimality conditions)
Let w be optimal for n and W its wealth. Then W > 0 a.s., and q := 1/W satisfies E[q R_{[n]}^a] ≤ 1 for all a.

Proof. E log W = G_n > −∞ gives W > 0 a.s. Fix a, let W_ε = (1−ε)W + εR_{[n]}^a. By optimality D_ε = (log W_ε − log W)/ε has E D_ε ≤ 0. By concavity D_ε increases as ε ↓ 0, to (R_{[n]}^a − W)/W. Since W_{1/2} ≥ W/2, D_{1/2} ≥ −2 log 2. Monotone convergence gives E[(R_{[n]}^a − W)/W] ≤ 0. ∎

## Lemma B (weak duality)
If q > 0 is a function of the first N periods with E[q R_{[N]}^a] ≤ 1 for all a, and E log q is finite, then G_N ≤ −E log q.

Proof. For any w with E log W finite, E log W + E log q = E log(qW) ≤ log E[qW] = log Σ_a w_a E[qR_{[N]}^a] ≤ 0. ∎

## Lemma C (a Loomis–Whitney/Finner inequality)
Let x_1,…,x_{n+1} be independent and let F_j ≥ 0 (j = 1,…,n+1) be a function of all coordinates except x_j. Then E ∏_j F_j^{1/n} ≤ ∏_j (E F_j)^{1/n}.

Proof. Prove more: let S_j be subsets of a finite index set and β_j > 0 weights with Σ_{j: S_j∋i} β_j = 1 for each i, and let F_j depend only on coordinates in S_j. Then E∏F_j^{β_j} ≤ ∏(E F_j)^{β_j}. Induct on the number of coordinates; with none, both sides agree. Integrate over one coordinate i with the others fixed. Factors with i ∉ S_j are constants. The others have exponents summing to 1, so Hölder bounds the integral by ∏_{j:S_j∋i}(E_i F_j)^{β_j}. What remains is an expression of the same form in the other coordinates, with sets S_j\{i}, for which the weights still sum to 1. Apply the induction hypothesis. The lemma is the case S_j = [n+1]\{j}, β_j = 1/n: each i lies in exactly n of the sets. ∎

## Proof of Theorem 1
Let q_n = 1/W be from Lemma A for n periods, a function q_n(R_1,…,R_n). Define on n+1 periods

q(R_1,…,R_{n+1}) = ∏_{j=1}^{n+1} q_n(R_{−j})^{1/n}, R_{−j} = all periods except j.

*Feasible.* Each period lies in exactly n of the n+1 sets [n+1]\{j}, so R_{[n+1]}^a = ∏_j (R_{[n+1]\{j}}^a)^{1/n}. Therefore q·R_{[n+1]}^a = ∏_j F_j^{1/n} with F_j = q_n(R_{−j})R_{[n+1]\{j}}^a. By Lemma C and Lemma A, E[qR_{[n+1]}^a] ≤ ∏_j (E F_j)^{1/n} ≤ 1.

*Value.* −E log q = (1/n)Σ_{j=1}^{n+1} (−E log q_n(R_{−j})) = ((n+1)/n) G_n, since all R_{−j} have the law of (R_1,…,R_n).

Lemma B gives G_{n+1} ≤ ((n+1)/n)G_n. ∎

## Proof of Theorem 2
*Corners.* If K_n = 0, then G_n = 0, and Lemma A gives E R_{[n]} = (E R)^n ≤ 1, so E R ≤ 1. By Jensen G_N ≤ log max(1,(E R)^N) = 0, and G_N ≥ 0, for all N. If K_n = 1, Lemma A with a = cash gives (E 1/R)^n ≤ 1, so E 1/R ≤ 1. Then q = 1/R_{[N]} is feasible in Lemma B, so G_N ≤ N E log R, attained at K = 1, for all N.

*Interior, n ≥ 2.* Write K = K_n ∈ (0,1), K' = K_{n+1}, and q as above. I show E q < 1, and also E[qR_{[n+1]}] < 1 when K' = 1. Then E[qW'] = (1−K')E q + K'E[qR_{[n+1]}] < 1 for the optimal W', and the proof of Lemma B gives G_{n+1} < −E log q = ((n+1)/n)G_n.

Let h(x) = 1/(1−K+Kx) for E q, or h(x) = x/(1−K+Kx) for E[qR]. The latter is needed only if K' = 1, and then P(R=0) = 0 because G_{n+1} is finite. The factors are F_j = h(∏_{i≠j}R_i). In Lemma C integrate first over R_1. The factors F_2,…,F_{n+1} all contain R_1 and have total weight 1. Hölder is an equality only if they are proportional as functions of R_1. Choose a < b in the support of R (a > 0 in the second case). Take R_2 near a and R_3,…,R_{n+1} near b, and set c = b^{n−2} > 0. Then F_2 at R_1 ≈ a, b is ≈ h(abc), h(b²c), and F_3 is ≈ h(a²c), h(abc). Proportionality would need h(abc)² = h(a²c)h(b²c). In both cases this reduces to

(1−K+Kca²)(1−K+Kcb²) − (1−K+Kcab)² = K(1−K)c(a−b)² = 0,

which is false. By continuity proportionality fails for R_1, R_2, R_3, … in neighbourhoods of positive probability, so Hölder is strict on a set of positive probability, where the remaining factor F_1 is positive. Everything is finite, so the final inequality is strict.

*Interior, n = 1.* Here q = 1/(W_1(R_1)W_1(R_2)), W_1(r) = 1−K+Kr. If G_2 = 2G_1, Jensen in Lemma B is an equality, so 1−K'+K'r_1r_2 = W_1(r_1)W_1(r_2) for all r_1, r_2 in the support. For a ≠ b in the support, evaluating at (a,a),(b,b),(a,b) gives K'(1−K')(a−b)² = 0. If K' = 0, then W_1(a) = W_1(b) = 1, so K = 0. If K' = 1, then W_1(r) = r at a and b, one of which is not 1, so K = 1. Both contradict 0 < K < 1. ∎

## Corollary (continuous time, geometric Brownian motion)
Assets follow correlated geometric Brownian motions, and G(t) is the optimal expected log growth of a long-only portfolio held for time t. Then G(t)/t is non-increasing in t > 0.
Proof. For s < t with s/t = M/N rational, apply Theorem 1 to periods of length t/N: G(t)/N ≤ G(s)/M. The function (w,t) ↦ E log Σ w_a R_t^a is jointly continuous by dominated convergence, since |log W| ≤ max_a |log R_t^a|. Hence G is continuous, and irrational ratios follow. ∎


# Part II. Two assets, leverage and short sales

One risky asset with gross return R ≥ 0, bounded and not constant, and cash. A fraction K may be any number in a set I = [−S, L] with 0 ≤ S ≤ ∞ and 1 ≤ L ≤ ∞, subject to no ruin: W = 1−K+KR_{[n]} ≥ 0 a.s. (Here R_{[n]} is the n-period product.) G_n is the supremum over such K, possibly +∞. It is attained when finite: if the admissible set is bounded, it is compact and the objective is upper semicontinuous, because W is bounded. The admissible set is unbounded only if S = ∞ and R ≤ 1 a.s., or L = ∞ and R ≥ 1 a.s.; then W ≥ 1 with W → ∞ on an event of positive probability, and G_n = ∞.

**Lemma D (fixed position).** Let K ∉ [0,1], let K be admissible for n+1 periods and let V_{n+1}(K) := E log(1−K+KR_{[n+1]}) > −∞. Then K is admissible for n periods and V_{n+1}(K)/(n+1) ≤ V_n(K)/n, strictly if R is not constant.

Proof. *Short, K = −q < 0.* Put θ = q/(1+q) ∈ (0,1). Then W = (1+q)(1−θR_{[k]}), and 1+q = 1/(1−θ). Expanding both logarithms gives, with m_j = E R^j,

V_k(K) = Σ_{j≥1} (θ^j/j)(1 − m_j^k). (1)

Validity: V_{n+1}(K) > −∞ means −E log(1−θR_{[n+1]}) = Σ_j θ^j m_j^{n+1}/j < ∞ (nonnegative terms, so expectation and sum may be exchanged). As m_j^n ≤ 1+m_j^{n+1}, the same sum with exponent n is finite, so Σ_j E(θR_{[n]})^j/j < ∞. This forces θR_{[n]} ≤ 1 a.s., so K is admissible for n, and (1) holds for k = n and k = n+1.
For m ≥ 0 the function k ↦ 1−m^k on k = 0, 1, 2, … is concave (second difference −m^k(1−m)^2 ≤ 0) and is 0 at k = 0. Hence (1−m^{n+1})/(n+1) ≤ (1−m^n)/n, with strict inequality unless m = 1. Sum over j. If R is not constant, m_1 = m_2 = 1 is impossible (it would give variance 0), so at least one term is strict.
*Leveraged, K > 1.* No ruin gives R_{[n+1]} ≥ (K−1)/K > 0, so R is bounded below by a positive constant. Write W = R_{[k]}(K − (K−1)/R_{[k]}). So V_k(K) = kE log R + V'_k, where V'_k is the growth of the short position −(K−1) in an asset with return 1/R. Apply the first case. ∎

**Theorem 3.** For every such I, g*_{n+1} ≤ g*_n for all n ≥ 1. If g*_{n+1} = g*_n is finite, the optimal K for both is 0 or is 1.

Proof. Let K be optimal for n+1. If K ∉ [0,1], then K ∈ I and Lemma D gives g*_{n+1} = V_{n+1}(K)/(n+1) < V_n(K)/n ≤ g*_n. If K ∈ [0,1], then K is optimal for the long-only problem, and Theorem 1 gives g*_{n+1} = g^{long}_{n+1} ≤ g^{long}_n ≤ g*_n, as [0,1] ⊂ I. If equality holds throughout, Theorem 2 makes the long-only optimum a corner, which is then optimal for the larger set as well. (If the supremum is +∞ at n+1, take admissible K_i with V_{n+1}(K_i) → ∞. Those in [0,1] are bounded by the finite long-only optimum, so eventually K_i ∉ [0,1], and Lemma D gives G_n = ∞.) ∎

**Remark (a cap below full investment reverses the order).** Let I = [−S, L] with 0 < L < 1. For R = r > 1 constant, g_n = (1/n)log(1−L+Lr^n) = φ(n log r)/n with φ(x) = log(1−L+Le^x) strictly convex and φ(0) = 0. So g*_n is strictly *increasing*. By continuity the same strict order holds for any finite range of n if R = r with probability 1−p and R = r' < 1 with small probability p. So for I = [−S, L] with L > 0, monotonicity for all return laws holds exactly when L ≥ 1.

# Part III. Several assets with short-sale limits

m assets with gross return vector R, taking finitely many values, i.i.d. over periods. Limits s = (s_1,…,s_m), 0 ≤ s_a < ∞: a portfolio w must satisfy Σ w_a = 1 and w_a ≥ −s_a when it is set up, and W ≥ 0 at the end. Cash is an asset with R = 1; for cash, s_a is a borrowing limit.

**Theorem 4.** g*_{kn} ≤ g*_n for all k, n ≥ 1. In particular n = 1 is always best.

Proof. Let w be optimal for n (if G_n = −∞ there is nothing to prove: see the end), W > 0 its wealth, q = 1/W. There are finitely many outcomes, so W is bounded away from 0, and moving a little from w towards any point v of the polytope Δ_s = {Σ w_a = 1, w_a ≥ −s_a} stays admissible. The derivative at the optimum is ≤ 0, so E[q Σ_a v_aR_{[n]}^a] ≤ 1 for all v ∈ Δ_s. The vertices of Δ_s are v^a: weight −s_b on each b ≠ a and 1+T_a on a, T_a = Σ_{b≠a}s_b. With κ_a = E[qR_{[n]}^a] ≥ 0 this says

(1+T_a)κ_a ≤ 1 + Σ_{b≠a} s_bκ_b. (2)

On kn periods let Q be the product of q over the k blocks. Then E[QR_{[kn]}^a] = κ_a^k. By (2) and convexity of x ↦ x^k,
κ_a^k ≤ ((1+Σ_{b≠a}s_bκ_b)/(1+T_a))^k ≤ (1+Σ_{b≠a}s_bκ_b^k)/(1+T_a).
So E[QΣ_a v_aR_{[kn]}^a] ≤ 1 at each vertex, hence on Δ_s. For any admissible W' on kn periods, E log W' + E log Q ≤ log E[QW'] ≤ 0, so G_{kn} ≤ −E log Q = kG_n. If G_n = −∞, every admissible n-period portfolio is ruined with positive probability. This cannot happen when some asset is positive in every outcome (for instance cash), which we assume. ∎

**Theorem 5.** Let m ≥ 3 and let at least one s_c > 0. Then for every n ≥ 2 there is a two-outcome return law with g*_{n+1} > g*_n. The excess can be made arbitrarily close to log(1+s_c)/(n+1) or larger.

Proof. Write ε = s_c. Asset c has return 1. Take U ≥ 2, M > 1+ε with M ≥ 2, and α = M^{−1/(n−1)} < 1. Two further assets A, B have returns

good outcome (probability 1−p): A = α, B = U; bad outcome (probability p): A = M, B = U^{−n}.

Any other assets are copies of B; write a and b for the total weights on A and on B with its copies, so W = 1−a−b+aA+bB. Let W_j be the wealth when j periods are bad.

*Upper bound for n periods, for any a, b (positive or negative) that avoid ruin.* Let β = U/(U−1) ≤ 2.
- j = 1: A = α^{n−1}M = 1 and B = U^{n−1}U^{−n} = 1/U. So W_1 = 1 − b(1−1/U). No ruin gives b ≤ β.
- j = 2: A = α^{n−2}M² = M' := M^{n/(n−1)} ≥ M ≥ 2 and B < 1. No ruin gives a(M'−1) ≥ −1 + b(1−B), so a ≥ −1/(M'−1) if b ≥ 0, and a ≥ −(1+|b|)/(M'−1) if b < 0.
- j = 0: W_0 = 1 − a(1−α^n) + b(U^n−1). If b ≥ 0, W_0 ≤ 2+βU^n. If b < 0, W_0 ≤ 2+|b|−|b|(U^n−1) ≤ 2, as U^n ≥ 4. Also, if b < 0, W_0 ≥ 0 gives |b|(U^n−1) ≤ 2+|b|, so |b| ≤ 2/(U^n−2) ≤ 1 and hence W_1 ≤ 2. If b ≥ 0, W_1 ≤ 1.
- j ≥ 2: W_0 ≥ 0 gives a ≤ (1+βU^n)/(1−α^n), and |a| ≤ 2 if a < 0, |b| ≤ 2. As A ≤ M^n and B ≤ 1, W_j ≤ e^C with C depending on U, M, n but not on p.

The probability of j ≥ 2 is at most n²p². Therefore
g*_n ≤ log U + (1/n)[log(β+2U^{−n}) + np log 2 + n²p²C]. (3)

*Lower bound for n+1 periods.* Hold −ε in c, a = (1+ε)/M in A, b = 1+ε−a in B. This is allowed.
- j = 0: W ≥ bU^{n+1} − ε.
- j = 1: B = U^nU^{−n} = 1, so W ≥ b−ε = 1−a > 0.
- j ≥ 2: A = α^{n+1−j}M^j ≥ α^{n−1}M² = M, so W ≥ aM − ε = 1.

Hence g*_{n+1} ≥ (1/(n+1))[(1−p)^{n+1} log((1+ε−a)U^{n+1}−ε) + (n+1)p log(1−a)]. (4)

Let p → 0 with U, M fixed, then U, M → ∞. The bound (3) minus log U tends to 0, and (4) minus log U tends to log(1+ε)/(n+1) > 0. ∎

*Reading.* B is the growth asset and A pays off only after two or more bad periods. Over n periods, one bad period leaves almost nothing in B and nothing extra in A, so any borrowing risks ruin. Over n+1 periods, one extra good period repairs B, so the borrowing limit can be used in full.

**Corollary.** In Theorem 5 the asset that may be shorted can be risky. Divide all returns by R^B: B becomes cash, c becomes a risky asset with return 1/B, and A becomes A/B. Weights do not change and E log W shifts by −nE log B, the same amount per period for every n. So with cash and two risky assets, no borrowing and short sales of one risky asset up to ε, the order also reverses.

**Theorem 6 (summary).** For m ≥ 2 assets with limits s ∈ [0,∞)^m, the statement "g*_{n+1} ≤ g*_n for every n and every return law" holds if and only if m = 2 or s = 0.
Proof. s = 0 is Theorem 1. For m = 2, divide by the return of one asset if it is positive in every outcome. If the relative gross return r is constant, choose the largest allowed risky weight for r>1 and the smallest for r<1. At r=1 all positions tie. The endpoint outside [0,1] satisfies Lemma D, whose concavity calculation also applies to a constant. The endpoints 0 and 1 give constant per-period growth. In the nonconstant case use Theorem 3 with K ∈ [−s_2, 1+s_1] ⊇ [0,1]. (By assumption some asset is positive in every outcome.) If m ≥ 3 and s ≠ 0, use Theorem 5. ∎

**Explicit examples (rational portfolio and dual calculations, floating-point logarithms in verify.py).**
1. Cash, A, B. Good (probability 0.9): A = 0.1, B = 2. Bad (0.1): A = 10, B = 0.2. No short sales. Borrowing up to 100% of wealth: g*_2 ≤ 0.51114, g*_3 ≥ 0.58055. Borrowing up to 50%: g*_2 ≤ 0.51114, g*_3 ≥ 0.53762.
2. No limit except no ruin. Three outcomes with probabilities 0.02, 0.88, 0.10: A = 0.25, 0.1, 10 and B = 1.2, 1.4, 0.4. Then g*_2 ≤ 0.26390 and g*_3 ≥ 0.29391.
The upper bounds use Lemma B's argument with q close to 1/W: E[qW'] ≤ 1+δ is checked at the vertices (example 1), or q is corrected so that E[qR^a] = 1 exactly for each asset (example 2). Lower bounds evaluate one explicit portfolio.

# Part IV. Power utility
One asset is cash and returns are bounded. For γ < 1, γ ≠ 0, let c_n = (1/n) max_w log (E W^γ)^{1/γ}, the certainty-equivalent growth rate per period. Relative risk aversion is 1−γ.

**Theorem 7.** If 0 < γ < 1 then c_{n+1} ≤ c_n for all n.
Proof. Let U_n = max E W^γ, attained at W, and s = γ/(1−γ) > 0. The difference-quotient argument of Lemma A applies to W^γ: (W_ε^γ − W^γ)/ε increases as ε ↓ 0 and at ε = 1/2 is ≥ −2W^γ. In the cash direction the limit is +∞ on {W = 0}, so W > 0 a.s. It also gives E[W^{γ−1}R^a] ≤ E W^γ = U_n. So q_n = W^{γ−1}/U_n satisfies E[q_nR^a] ≤ 1, and E q_n^{−s} = U_n^{s}·E W^γ = U_n^{1/(1−γ)}.
Define q on n+1 periods as in Theorem 1. As there, E[qR^a] ≤ 1. Lemma C also gives E q^{−s} = E∏_j (q_n(R_{−j})^{−s})^{1/n} ≤ (E q_n^{−s})^{(n+1)/n} = U_n^{(n+1)/(n(1−γ))}.
For any wealth W' on n+1 periods, Hölder gives E W'^γ = E[(qW')^γ q^{−γ}] ≤ (E qW')^γ (E q^{−s})^{1−γ} ≤ U_n^{(n+1)/n}. Take logs and divide by γ(n+1). ∎

For γ < 0 the last step needs a lower bound on E q^{−s} with −s ∈ (0,1), and Lemma C goes the wrong way.

**Theorem 8.** For every γ < 0 there is a one-risky-asset example with c_3 > c_2.
Proof. Let R = e^{s} or e^{−s}, each with probability 1/2, s > 0.
*n = 2.* R_{[2]} ≤ 1 with probability 3/4, and there W ≤ 1, so W^γ ≥ 1. Hence E W^γ ≥ 3/4 for every K and c_2 ≤ log(3/4)/(2γ) = 0.1438…/|γ|.
*n = 3.* Take K = e^{−s/2}. With probability 1/2, R_{[3]} ≥ e^{s} and W ≥ e^{s/2}; otherwise W ≥ 1−K. So E W^γ ≤ ½(1−e^{−s/2})^γ + ½e^{γs/2} → 1/2 as s → ∞, and c_3 has a lower bound tending to log(1/2)/(3γ) = 0.2310…/|γ|. For large s, c_3 > c_2. ∎

*Explicit case, γ = −1, R = 100 or 1/100.* Splitting K at .001 gives E[1/W]>.75024 using either the loss-loss excess or the win-win term, hence c_2<.1438. For n = 3 and K = 0.07, E[1/W] ≈ 0.5846 (exact rational arithmetic in verify.py), so c_3 ≥ 0.1789.

**Remark.** For every γ < 1 (log included as γ = 0), c_{kn} ≤ c_n still holds. After the first (k−1)n periods the drifted weights are again in Δ, so conditionally the last n periods do no better than the optimum for n. Induct on k. In particular n = 1 is always best, and only comparisons between non-multiples can reverse.

# Part V. Fixed stakes
X_1, X_2, … are i.i.d. vectors of net payoffs per unit staked on d bets, bounded, dependent across bets in any way. Before a block of n rounds the bettor chooses stakes w ∈ 𝒲 as fractions of current wealth, and keeps the *currency amounts* fixed for the n rounds. So the wealth ratio over the block is 1+w·S_n, S_n = X_1+…+X_n, required to be ≥ 0 a.s. at the end. 𝒲 ⊂ ℝ^d is any set not depending on n (caps, no short bets, leverage, …). For γ < 1 let v_n(w) = E log(1+w·S_n) if γ = 0 and v_n(w) = (1/γ) log E(1+w·S_n)^γ otherwise, and h_n = sup_w v_n(w)/n over admissible w.

For the strict assertion assume the attained value is finite, and exclude ruin as in the statement.

**Theorem 9.** For every γ < 1 (relative risk aversion 1−γ > 0), every 𝒲 and every n ≥ 1, h_{n+1} ≤ h_n. If the supremum at n+1 is attained at w with P(w·X ≠ 0) > 0, then h_{n+1} < h_n.

Proof. Let w be admissible for n+1 with v_{n+1}(w) > −∞, and Y_i = w·X_i, x = −ess inf Y_i. Then (n+1)x ≤ 1, so nx < 1 and w is admissible for n, with 1+w·S_n ≥ min(1, 1/(n+1)); all v_n(w) below are finite. Let φ(t) = E e^{−tY_1}, t > 0. By independence E e^{−t(1+w·S_k)} = e^{−t}φ(t)^k for k = 0, n, n+1. For z > 0:

- log z = ∫_0^∞ (e^{−t} − e^{−tz}) dt/t;
- z^γ = (γ/Γ(1−γ)) ∫_0^∞ (1−e^{−tz}) t^{−1−γ} dt for 0 < γ < 1;
- z^γ = (1/Γ(−γ)) ∫_0^∞ e^{−tz} t^{−γ−1} dt for γ < 0.

Put z = 1+w·S_k and take expectations (integrands of fixed sign for each outcome, finite expectations, so Fubini applies):

- γ = 0: v_k(w) = ∫ e^{−t}(1−φ(t)^k) dt/t. For φ ≥ 0, k ↦ 1−φ^k is concave, so k ↦ v_k(w) is concave.
- 0 < γ < 1: E z^γ = const·∫(1−e^{−t}φ(t)^k) t^{−1−γ} dt is concave in k and positive, so its logarithm, and v_k(w), are concave in k.
- γ < 0: E z^γ = const·∫ e^{−t}t^{−γ−1}φ(t)^k dt is log-convex in k by Hölder. Dividing the logarithm by γ < 0 makes v_k(w) concave in k.

In each case v_0(w) = 0. Concavity at the points 0, n, n+1 gives v_{n+1}(w)/(n+1) ≤ v_n(w)/n ≤ h_n. Take the supremum over w.
Strictness: φ is convex with φ(0) = 1. Unless Y = 0 a.s., φ is strictly convex, so φ(t) = 1 for at most one t > 0. Then the concavity above is strict (for γ < 0, Hölder is an equality only if φ is constant). ∎

**Relation to Parts III and IV.** If one-period returns are R = 1+δX with δ small and weights are w/δ, then W = 1+w·S_n+O(δ) for fixed n. So with small moves, however high the leverage, holdings that ride behave like fixed stakes, for which no reversal exists. This remark is heuristic; no uniform statement is proved.

# Part VI. A growth asset with only small moves
Setting of Part III with cash and two risky assets A, B, no short sales, borrowing at most ε > 0.

**Theorem 10.** Let 0 < D < 1 and 0 < η < 1. Let k ≥ 1 be the least integer with D^k < ε/(1+ε), and let 1 < ρ < 1+1/k. There is a two-outcome law such that ordinary periods move both A and B by a factor within (1−η, 1+η); in the other, rare outcome ("crash") B is multiplied by D and A rises; and for some n_1 ≥ ρn_0, n_0 > k+1,
g*_{n_0} < g*_{n_0+1} < … < g*_{n_1}.
D may be as close to 1 as desired, so every move of B can be small. Only the hedge A needs a large move.

Proof. Ordinary (probability 1−p): B = u = e^r, A = α. Crash (probability p): B = D, A = M. Let θ = log(ε/((1+ε)D^k)) > 0, n_1 = ⌊θ/r⌋, n_0 = ⌊n_1/ρ⌋, β = (k+1−kρ)/2 > 0, N > 2/β, M = r^{−N}, α = M^{−k/(n_0−k)}. As r → 0, n_0 grows like θ/(ρr), so α → 1. Let n_0 ≤ n ≤ n_1 and x_n = D^k u^{n−k} ≤ ε/(1+ε). Put b_n = 1/(1−x_n) ≤ 1+ε, c = (D/u)^k and

F(n) = (1/n) log(1+b_n(u^n−1)) = (1/n)[nr + log(1−c) − log(1−cu^n)].

(The two forms agree: x_n = cu^n and 1−cu^n+u^n−1 = u^n(1−c).)

*Upper bound.* With exactly k crashes, A = α^{n−k}M^k ≤ 1 and B = x_n, so no ruin and a, b ≥ 0 give 0 ≤ W ≤ 1−b(1−x_n), i.e. b ≤ b_n. With no crash W ≤ 1+b_n(u^n−1), because α < 1. With crashes W is bounded independently of p, and this has probability ≤ np. So limsup_{p→0} g*_n ≤ F(n).

*Lower bound.* Hold a = 2εM^{−β} in A and b = b_n − 2(1+ε)a in B (positive for small r; a+b ≤ 1+ε). With j ≤ k crashes B = D^ju^{n−j} ≥ x_n, so W ≥ 1−a−b(1−x_n) = −a+2(1+ε)a(1−x_n) ≥ a > 0, since 1−x_n ≥ 1/(1+ε). With j ≥ k+1 crashes A ≥ α^{n−k−1}M^{k+1} = M^{k+1−k(n−k−1)/(n_0−k)} ≥ M^β for small r, because the exponent is at least a quantity tending to k+1−kρ = 2β. So W ≥ −ε+aM^β = ε > 0. With no crash W ≥ 1+b_n(u^n−1) − C_1a, with C_1 depending only on ε, D. Hence liminf_{p→0} g*_n ≥ F(n) − C_2a, with C_2 depending only on ε, D.

*F increases.* Let Ψ(y) = yr + log(1−c) − log(1−ce^{ry}), so nF(n) = Ψ(n) and Ψ(0) = 0. With x = ce^{ry} ≥ c ≥ D^k/2 (small r), Ψ'' = r²x/(1−x)² ≥ r²D^k/2. As Ψ(0) = 0, (Ψ(y)/y)' = y^{−2}∫_0^y sΨ''(s)ds ≥ r²D^k/4. So F(n+1)−F(n) ≥ r²D^k/4.

Since a = 2εr^{Nβ} = o(r²), fix r so small that C_2a < r²D^k/8, and then take p small enough for all n in the finite range. ∎

*Reading.* The hedge pays only after k+1 crashes. After k crashes a portfolio that borrows survives only if ordinary growth has rebuilt enough of B. A longer interval gives more time for that and permits more borrowing.

**Numerical examples** (borrowing up to 300%, crash probability 10^{−4}, B gains 2% in ordinary periods).
1. k = 1: B loses 40% in a crash; A is multiplied by 100^{−1/7} = 0.518 or 100. Growth per period rises at each step from n = 6 to n = 10, by 3.9% overall (duality bounds in verify.py).
2. k = 2: B loses only 20% in a crash; A is multiplied by 0.1 or 1000. Growth per period rises at each step from n = 8 to n = 10, by 3.9% overall (rational certificate in verify.py).
In both the hedge loses much of its value in ordinary periods; the theorem needs very long intervals to make that loss small.
