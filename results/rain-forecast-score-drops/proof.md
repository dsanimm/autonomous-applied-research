# Proofs

## Setting
A (forecast) and B (observed) are nonnegative fields on the square grid, not both zero. Either they have finite support and sums run over every window position in the plane (**full-window convention**), or the grid is periodic. For odd n, A_n(x) is the sum of A over the n×n window centred at x. Dividing by n² does not change the score

FSS_n = 1 − Σ(A_n−B_n)² / (ΣA_n² + ΣB_n²) = 2P_n/E_n,  P_n = ΣA_nB_n,  E_n = ΣA_n²+ΣB_n².

Write D = A−B, T_n(j) = max(n−|j|,0) for integers j, and T_n(h) = T_n(h₁)T_n(h₂) for a lag h=(h₁,h₂). Let ρ_AB(h) be the average over ±h of Σ_x A(x)B(x+h), let ρ_DD(h) = Σ_x D(x)D(x+h), and ρ̄ = (ρ_AA+ρ_BB)/2. Counting pairs of cells that share a window gives

P_n = Σ_h T_n(h) ρ_AB(h),  E_n/2 = Σ_h T_n(h) ρ̄(h),  ρ̄ − ρ_AB = ρ_DD/2.   (1)

On a periodic grid the sums run over all integer lags and the ρ are periodic. Because A,B ≥ 0, ρ_AB ≥ 0 and ρ̄ ≥ 0.

A finitely supported even function k on lags is *positive definite* if its cosine series is ≥ 0 at every frequency. Then Σ_h k(h)ρ_XX(h) ≥ 0 for every field X, since this is the integral (or, on a periodic grid, the sum) over frequencies of that series times |X̂|². Facts used:
- T_w is positive definite: its series is (sin(wθ/2)/sin(θ/2))².
- If τ is positive definite, so is 2τ(h)−τ(h−s)−τ(h+s): its series is multiplied by 2−2cos sθ ≥ 0.
- Nonnegative combinations, and products f(h₁)g(h₂), of positive definite functions are positive definite.

## Theorem 1 (width 1 to width m)
For odd m ≥ 3, FSS_1 − FSS_m ≤ (m−1)/(m+1). The constant cannot be lowered, even for 0/1 fields with equal numbers of rain cells. For m=3 it is 1/2.

**Bound.** (On a periodic grid smaller than the window, cells are counted with multiplicity.) Let c = FSS_1 and y = 1−c, so P_1 = cE_1/2 and ΣD² = yE_1. The lag-0 term of (1) gives P_m ≥ m²P_1. By Cauchy–Schwarz on each window, ΣD_m² ≤ m⁴ΣD². As E_m = 2P_m+ΣD_m² and z/(z+d) increases in z and decreases in d,

FSS_m ≥ m²c/(m²c+m⁴y) = c/(c+m²y).

Hence FSS_1−FSS_m ≤ c − c/(c+m²y) = (m²−1)y(1−y)/(1+(m²−1)y). (If c=0 the difference is ≤ 0.) This is ≤ (m−1)/(m+1) exactly when (m+1)²y(1−y) ≤ 1+(m²−1)y, that is when (m+1)²y² − 2(m+1)y + 1 = ((m+1)y−1)² ≥ 0. ∎

**Sharpness.** Take mM² single cells common to both fields, any two at least m apart in some coordinate. Give A one extra M×M block and B another, all far apart. Rain frequencies are equal and FSS_1 = mM²/(mM²+M²) = m/(m+1). At width m the single cells contribute m²·mM² to P_m and to E_m/2. Each block contributes 0 to P_m and at least m⁴(M−m+1)² to its own ΣA_m² or ΣB_m². So FSS_m ≤ m³M²/(m³M²+m⁴(M−m+1)²) → 1/(m+1) as M → ∞, and the fall tends to (m−1)/(m+1). ∎

**Threshold crossed twice.** For m=3 the scores approach 0.75 and 0.25. In a large domain f₀ is as small as we like, so 0.5+f₀/2 is as near 0.5 as we like. The forecast passes at width 1 and fails at width 3. With windows centred in the domain and zeros outside, a width of at least 2L−1 on an L×L domain gives A_n=B_n=constant, so the score is 1 and it passes again.

## Theorem 2 (all successive odd widths)
For every odd n ≥ 1, FSS_n − FSS_{n+2} ≤ 1/2; by Theorem 1 the constant is the best possible. For odd n ≥ 7, FSS_n − FSS_{n+2} ≤ [1−((n+2)/(n+6))²]·FSS_n ≤ 8/(n+6).

n=1 is Theorem 1.

### n ≥ 7: the second bound
**Lemma.** For a nonnegative sequence a and n ≥ 7, Σa_{n+2}² ≤ (1+6/n) Σa_n².

Let τ(j) = max(2−6|j|/n, 0). It is even, nonnegative, and convex and nonincreasing for j ≥ 0 with finite support. It is therefore a nonnegative combination of T_1,T_2,… (weights are its second differences), hence positive definite. So is k(h) = 2τ(h)−τ(h−n)−τ(h+n). Claim: for every integer h,

T_{n+2}(h) + k(h) ≤ (1+6/n)T_n(h).   (2)

By symmetry let h ≥ 0; τ vanishes for |j| ≥ n/3, so τ(h+n)=0.
- 0 ≤ h < n/3: k = 4−12h/n. Left: n+6−h−12h/n. Right: n+6−h−6h/n.
- n/3 ≤ h ≤ 2n/3: k = 0. Left: n−h+2. Right: n−h+6(n−h)/n ≥ n−h+2.
- 2n/3 < h ≤ n: k = −2+6(n−h)/n. Left = n−h+6(n−h)/n = right.
- h = n+1: left = 1−(2−6/n) = 6/n−1 < 0 = right.
- h ≥ n+2: left = −τ(h−n) ≤ 0 = right.

Multiply (2) by ρ_aa(h) ≥ 0, sum, and use Σkρ_aa ≥ 0. ∎

Apply the lemma along rows and then along columns (partial window sums stay nonnegative): E_{n+2} ≤ (1+6/n)²E_n. Also T_{n+2}(j) ≥ ((n+2)/n)T_n(j) for every j, so P_{n+2} ≥ ((n+2)/n)²P_n. Dividing, FSS_{n+2} ≥ ((n+2)/(n+6))²FSS_n. With x=4/(n+6), 1−(1−x)² ≤ 2x = 8/(n+6). For n ≥ 9 the bracket is at most 1−(11/15)² = 104/225 < 1/2, as it decreases in n. This settles n ≥ 9.

### n = 3, 5, 7: the 1/2 bound
If FSS_n < 1/2 there is nothing to show. Otherwise choose θ ∈ {0.5,0.6,0.7,0.8,0.9} with θ ≤ FSS_n ≤ θ+0.1. It is enough to show FSS_{n+2} ≥ t := θ−0.4, since the fall is then at most 0.1+0.4.

Suppose λ ≥ 0 and a positive definite k satisfy, at every lag,

λT_n(h) − T_{n+2}(h) ≤ k(h) ≤ λθT_n(h) − tT_{n+2}(h).   (3)

Then by (1), ρ_AB ≥ 0 and ρ̄ ≥ 0,

[P_{n+2} − tE_{n+2}/2] − λ[P_n − θE_n/2] = Σ(T_{n+2}−λT_n)ρ_AB + Σ(λθT_n−tT_{n+2})ρ̄ ≥ Σk(ρ̄−ρ_AB) = ½Σkρ_DD ≥ 0.

FSS_n ≥ θ makes the second bracket ≥ 0, so the first is ≥ 0, i.e. FSS_{n+2} ≥ t.

The table gives λ and k. V_{w,s}(j) = 2T_w(j)−T_w(j−s)−T_w(j+s), and F·G stands for F(h₁)G(h₂)+G(h₁)F(h₂). All numbers are in units of 10⁻⁵. Each k is positive definite by the facts above. Every function involved is zero once a coordinate reaches n+2 (w+s ≤ n+2), so (3) is a finite check in integers over 0 ≤ h₁ ≤ h₂ ≤ n+1: 15, 28 and 45 lags. It can be done by hand or spreadsheet; `verify.py` does it in integer arithmetic.

| n | θ | λ | k |
|---|---|---|---|
| 3 | 0.5 | 200165 | 952 T_5·V_{1,4} + 11113 T_5·V_{2,3} + 1129 V_{2,2}·V_{2,3} + 4565 V_{2,3}·V_{2,3} |
| 3 | 0.6 | 316804 | 952 T_5·V_{1,4} + 21113 T_5·V_{2,3} + 1129 V_{2,2}·V_{2,3} + 9565 V_{2,3}·V_{2,3} |
| 3 | 0.7 | 400118 | 952 T_5·V_{1,4} + 31113 T_5·V_{2,3} + 1129 V_{2,2}·V_{2,3} + 14565 V_{2,3}·V_{2,3} |
| 3 | 0.8 | 462603 | 952 T_5·V_{1,4} + 41113 T_5·V_{2,3} + 1129 V_{2,2}·V_{2,3} + 19565 V_{2,3}·V_{2,3} |
| 3 | 0.9 | 511203 | 952 T_5·V_{1,4} + 51113 T_5·V_{2,3} + 1129 V_{2,2}·V_{2,3} + 24565 V_{2,3}·V_{2,3} |
| 5 | 0.5 | 106800 | 1250 T_6·V_{2,5} + 11250 T_7·V_{2,5} + 1875 V_{2,5}·V_{2,5} + 1875 V_{2,5}·V_{3,4} |
| 5 | 0.6 | 189833 | 1250 T_6·V_{2,5} + 14375 T_7·V_{2,5} + 6875 T_7·V_{3,4} + 8750 V_{2,5}·V_{3,4} |
| 5 | 0.7 | 244429 | 1250 T_6·V_{2,5} + 19375 T_7·V_{2,5} + 11875 T_7·V_{3,4} + 13750 V_{2,5}·V_{3,4} |
| 5 | 0.8 | 303809 | 1250 T_6·V_{2,5} + 17285 T_7·V_{2,5} + 23965 T_7·V_{3,4} + 11660 V_{2,5}·V_{3,4} + 7090 V_{3,4}·V_{3,4} |
| 5 | 0.9 | 280877 | 1250 T_6·V_{2,5} + 47961 T_7·V_{2,5} + 3289 T_7·V_{3,4} + 18586 V_{2,5}·V_{2,5} + 5164 V_{2,5}·V_{3,4} |
| 7 | 0.5 | 78780 | 1987 T_7·V_{2,7} + 2736 T_7·V_{3,6} + 2454 T_8·V_{2,7} + 7500 T_9·V_{2,7} + 602 V_{4,4}·V_{4,5} |
| 7 | 0.6 | 123724 | 11075 T_7·V_{2,7} + 4202 T_7·V_{3,6} + 1713 T_8·V_{2,7} + 12500 T_9·V_{2,7} + 231 V_{4,4}·V_{4,5} |
| 7 | 0.7 | 156274 | 19904 T_7·V_{2,7} + 5513 T_7·V_{3,6} + 1250 T_8·V_{2,7} + 17292 T_9·V_{2,7} + 208 T_9·V_{3,6} |
| 7 | 0.8 | 181338 | 28299 T_7·V_{2,7} + 6562 T_7·V_{3,6} + 1250 T_8·V_{2,7} + 21736 T_9·V_{2,7} + 764 T_9·V_{3,6} |
| 7 | 0.9 | 200833 | 36694 T_7·V_{2,7} + 7611 T_7·V_{3,6} + 1250 T_8·V_{2,7} + 26181 T_9·V_{2,7} + 1319 T_9·V_{3,6} |

∎

## Proposition 3 (windows centred inside the domain only, zeros outside)
This common software convention drops windows centred outside the domain. If no rain lies within (n+1)/2 cells of the edge, nothing changes between widths n and n+2 and Theorem 2 applies. In general, on a domain at least (m+1)/2 cells wide, each cell still lies in at least ((m+1)/2)² windows, so P_m ≥ ((m+1)/2)²P_1, while ΣD_m² ≤ m⁴ΣD² still holds. With R = m⁴/((m+1)/2)² in place of m², the algebra of Theorem 1 gives FSS_1−FSS_m ≤ (√R−1)/(√R+1). For m=3, √R = 9/2 and the bound is 7/11 ≈ 0.636. It exceeds 1/2 for a reason: common single cells three apart along the edges lie in only 6 windows, and with one block in each field away from the edges the fall tends to (√13.5−1)/(√13.5+1) ≈ 0.572. For general nonnegative fields 7/11 is reached in the limit (one common corner cell of large weight; `referee_report.md`, section 5). For 0/1 fields the exact maximum from 1 to 3, and sharp bounds for n ≥ 3 with rain at the edge, are not settled here.

## Proposition 4 (a condition that excludes reversals)
Full-window or finite-support setting. For odd m and i ≥ 0 let X_m(i) = Σ T_m(h₂)ρ_AB(h) and W_m(i) = Σ T_m(h₂)ρ̄(h), both over lags with |h₁| = i. Suppose X_m(i)W_m(i′) ≥ X_m(i′)W_m(i) for all i > i′ ≥ 0 and all odd m (the ratio of forecast–observed pairs to same-field pairs never falls as separation grows), and likewise with the axes exchanged. Then FSS_n is nondecreasing in n, so for any fixed threshold the passing widths, if any, are all widths from some smallest one upward.

**Proof.** For n×m windows FSS = P/(E/2) with P = ΣT_n(i)X_m(i), E/2 = ΣT_n(i)W_m(i). Writing ′ for n+2,

P′(E/2) − P(E′/2) = Σ_{i>i′} [T_{n+2}(i)T_n(i′) − T_n(i)T_{n+2}(i′)]·[X_m(i)W_m(i′) − X_m(i′)W_m(i)].

The second factor is ≥ 0 by hypothesis. The first is ≥ 0: if i ≥ n it is T_{n+2}(i)T_n(i′) ≥ 0; if i < n it equals (n+2−i)(n−i′)−(n−i)(n+2−i′) = 2(i−i′) > 0. So widening one side never lowers the score. Widen first one side, then the other: FSS_{n×n} ≤ FSS_{(n+2)×n} ≤ FSS_{(n+2)×(n+2)}. ∎

The condition is sufficient, not necessary.

## Smallest example (direct arithmetic)
Zero-padded 5×5 domain, cells numbered (row, column) from 0. Forecast rain at (0,0),(0,3),(4,0); observed rain at (0,0),(3,3),(4,0). Then f₀ = 3/25 and the threshold is 0.56. Scores at widths 1,3,5,7,9 are 2/3, 16/31, 25/28, 0.9819, 1.
