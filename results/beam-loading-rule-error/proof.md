# Proof

## 0. Setting
Prismatic Euler–Bernoulli beam (constant EI, no shear deformation), n spans, no cantilevers, unyielding supports that give no rotational restraint at interior supports. Each outer end is pinned, fixed, or held by a linear rotational spring. A downward uniform load w may be placed on any set of spans (partial loading of a span is treated below). Scale lengths so that the shortest span is 1 and all spans lie in [1, r]. Fix an interior support S. "Rule k" loads, on each side of S, the spans in positions 1, 3, …, 2k−1 counted from S (those that exist). Rule 1 is the adjacent-spans rule.

**One side.** Let a_1, …, a_m be the spans on one side of S, counted outward. Define c_m = γ, where γ = 0 for a pinned end, 1/2 for a fixed end and a value between for a spring (γ = a_m/(2a_m+κ), κ ≥ 0). Define u_j = a_j(2 − c_j) for all j ≤ m, and for j < m

  c_j = a_j/(2a_j + u_{j+1}).    (1)

Backwards induction gives 0 ≤ c_j ≤ 1/2 and 1.5a_j ≤ u_j ≤ 2a_j; also c_j > 0 for j < m.

**Moment at S.** With hogging moments M_i at the supports, the three-moment equation at an interior support between spans p and q is

  p M_{i−1} + 2(p+q) M_i + q M_{i+1} = (w_p p³ + w_q q³)/4,

and at a sprung outer end (2a_m+κ)M_end + a_m M_prev = w a_m³/4 (a pinned end has M_end = 0, the limit κ → ∞). The matrix A is symmetric, so M_S = Σ x_i·(right side)_i where A x = e_S. Away from S, eliminating inward from the ends gives x_{next outward} = −c_j x_{inner} across span j, with c_j from (1). At S, x_S = 1/Δ with Δ = 2(a_1+b_1) − a_1c_1 − b_1d_1 > 0, where b, d are the quantities of the other side. The load on span j enters the equations at both its ends, so its contribution to M_S is

  (w/4Δ)·(−1)^{j−1}·c_1⋯c_{j−1}·(1 − c_j)·a_j³.    (2)

(For j = m with a pinned end the outer term is absent, consistent with c_m = 0.) Hence odd positions increase hogging and even positions reduce it. The worst set of whole spans is every odd position on both sides. The factor w/4Δ is common to all loads and cancels in ratios.

**Partial loading of a span is no worse.** By reciprocity the influence line of M_S inside span j is proportional to the deflection caused by end moments x and −c_j x, that is, to z(L−z)[(2L−z) − c_j(L+z)] with L = a_j and 0 ≤ z ≤ L. As c_j ≤ 1/2, the bracket is at least (2L−z) − (L+z)/2 = 1.5(L−z) ≥ 0. So it has one sign per span, and full-span loading is extreme.

Define T_j = (1−c_j)a_j³ + c_j c_{j+1} T_{j+2}, with T_j = 0 for j > m. By (2), the true maximum contribution of one side is (w/4Δ)·T_1.

## 1. Lemma 1: T_j ≤ r² u_j / 2 for every j
Backwards induction on j. If j = m or j = m−1 then T_j = (1−c_j)a_j³ ≤ r²a_j(1−c_j/2) = r²u_j/2.

For j ≤ m−2 write a = a_j, c = c_j, and h = c_{j+1}u_{j+2} = a_{j+1}u_{j+2}/(2a_{j+1}+u_{j+2}). The induction hypothesis gives T_j ≤ (1−c)a³ + c h r²/2. After dividing by r², it is enough that

  (1−c)a(a/r)² + ch/2 ≤ a(1−c/2).    (3)

*Case a ≥ r/2.* h increases in a_{j+1} ≤ r and in u_{j+2} ≤ 2r, so h ≤ 2r²/(4r) = r/2 ≤ a. The left side of (3) is at most (1−c)a + ca/2, which is the right side.

*Case a < r/2.* h < a_{j+1} and u_{j+1} ≥ 1.5a_{j+1}, so ch = ah/(2a+u_{j+1}) < a·a_{j+1}/(1.5a_{j+1}) = 2a/3. The left side of (3) is below (1−c)a/4 + a/3. Right minus left exceeds a[1 − c/2 − (1−c)/4 − 1/3] = a[5/12 − c/4] ≥ a(5/12 − 1/8) > 0. ∎

## 2. Theorem 1 (adjacent spans only)
**The largest value of (true)/(Rule 1), over all n and all spans in [1, r], is F(r) = 1 + r³/(5+6r) for r ≤ 3/2 and 1 + r³/(2+4r+2√(6r)) for r ≥ 3/2.**

*Upper bound.* For each side let Y = (1−c_1)a_1³ > 0 and X = c_1c_2T_3 (X = 0 if m < 3). Then

  ratio − 1 = (X + X')/(Y + Y') ≤ max(X/Y, X'/Y'),

so one side suffices. From (1), c_1/(1−c_1) = a_1/(a_1+u_2), c_2 = a_2/(2a_2+u_3) and u_2 = a_2(3a_2+2u_3)/(2a_2+u_3). Therefore

  X/Y = a_2T_3/(a_1²(a_1+u_2)(2a_2+u_3)) = T_3 / ( a_1²[ 3a_2 + 2a_1 + 2u_3 + a_1u_3/a_2 ] ).

The denominator increases in a_1 ≥ 1. With Lemma 1, X/Y ≤ (r²u_3/2)/(3a_2+2+u_3(2+1/a_2)). This increases in u_3 ≤ 2r, so

  X/Y ≤ r³/(2 + 4r + 3a_2 + 2r/a_2).

On [1, r], 3a_2+2r/a_2 is smallest at a_2 = √(2r/3) if r ≥ 3/2 (value 2√(6r)), and otherwise at a_2 = 1 (value 3+2r). This gives F.

*Attained.* Take the pinned six-span beam r, a, 1 | 1, a, r with a = max(1, √(2r/3)). Then c_3 = 0, T_3 = r³ and u_3 = 2r, so every inequality is an equality on both sides. ∎

*Consequences.* The bound function increases with r. F(r) → ∞ as r → ∞, so no bound exists without a limit on span ratio. For n ≥ 6 the same value is the maximum over beams with *at most* n spans. For equal spans F = 12/11.

## 3. Beams with fewer than six spans (pinned outer ends)
**n ≤ 3: no error. n = 4: the maximum of ratio − 1 is r³/(6+8r+12√r). n = 5: it is r³/(5+7r+√(105r)) for r ≥ 21/20 and r³/(10.25+12r) for r ≤ 21/20.**

Some side needs at least three spans for any error, and then the other side has one or two spans, no X, and Y' = B. A single pinned span gives B = b_1³ ≥ 1. Two spans give B = b_1³[1/2 + b_2/(2(b_1+b_2))], which increases in b_2; at b_2 = 1 it is b_1³(b_1+2)/(2(b_1+1)), which increases in b_1. So B ≥ 3/4. Write B_0 for the minimum, 1 or 3/4. Then

  ratio − 1 = T_3/Q,  Q = (Y+B)/(c_1c_2) = (1/c_2)[a_1³ + 2B + u_2(a_1² + B/a_1)].

Q increases in B, so replace B by B_0 ≤ 1. The bracket then increases in a_1 ≥ 1, as its derivative is 3a_1² + u_2(2a_1 − B_0/a_1²) > 0. At a_1 = 1, using 1/c_2 = 2+u_3/a_2 and u_2/c_2 = 3a_2+2u_3,

  Q ≥ (1+2B_0)(2+u_3/a_2) + (1+B_0)(3a_2+2u_3).

Q's bound has the form α+βu_3 with α, β > 0, so Lemma 1 and u_3 ≤ 2r again give the maximum at u_3 = 2r, T_3 = r³. For B_0 = 1 the denominator is 6+8r+6(a_2+r/a_2), smallest at a_2 = √r. For B_0 = 3/4 it is 5+7r+5.25a_2+5r/a_2, smallest at a_2 = √(20r/21) if that is ≥ 1, otherwise at 1. When n = 5 the split 1+4 has B_0 = 1, which gives a larger denominator than the split 2+3, so 2+3 governs. Equality holds for 1 | 1, √r, r and for 1, 1 | 1, a_2, r. ∎

## 4. Theorem 2 (Rule k)
For a side with at least 2k+1 spans put V_{2k+1} = 1, V_j = 1/(c_j⋯c_{2k}), D_j = V_j − V_{j+1}, x_j = a_{j+1}/a_j and u = u_{2k+1}. Dividing the omitted part by the loaded part,

  X/Y = T_{2k+1} / Σ_{j odd, j<2k} a_j³ D_j,    (4)

because c_1⋯c_{j−1}(1−c_j)/(c_1⋯c_{2k}) = (1−c_j)V_j = D_j. (A side with fewer spans has X = 0.) From 1/c_j = 2 + x_j(2−c_{j+1}) and c_{j+1}V_{j+1} = V_{j+2},

  D_{2k} = 1 + u/a_{2k}, V_{2k} = 2 + u/a_{2k}; for j < 2k: D_j = V_{j+1} + x_jV_{j+1} + x_jD_{j+1}, V_j = V_{j+1} + D_j.    (5)

So every D_j is a sum of positive multiples of products of powers of the spans and u (a posynomial), and is affine in u with positive coefficients. Only a_1³D_1 = a_1³V_2 + a_1²a_2(V_2+D_2) contains a_1, and it increases in a_1. By Lemma 1, (4) is at most (r²u/2)/(α+βu), which increases in u ≤ 2r. Hence, with P_k denoting the sum in (4) at a_1 = 1 and u = 2r,

  **worst (true)/(Rule k) − 1 = E_k(r) = r³ / min{ P_k(a_2,…,a_{2k}) : 1 ≤ a_i ≤ r },**    (6)

attained by the symmetric pinned beam with 2k+1 spans on each side and end spans r. In the variables log a_i, log P_k is convex (a log-sum-exp), so any point of the box meeting the first-order conditions for the box (derivative 0 inside, ≥ 0 at a lower limit, ≤ 0 at an upper limit) is a global minimum.

**Closed form for k = 2.** Expanding (5),

  P_2 = (3a_4+4r)·G + (1+r/a_4)·D,
  G = 3a_2/a_3 + 2/a_3 + 4 + 2/a_2 + a_3²,  D = 12a_2 + 8 + 12a_3 + 6a_3/a_2 + 2a_3³.

At a_2 = a_3 = 1: G = 12, D = 40, P_2 = 36a_4 + 40r/a_4 + 40 + 48r. The minimum over a_4 in [1, r] is at a_4 = √(10r/9) when r ≥ 10/9 and at a_4 = r when r ≤ 10/9 (where the slope at r is still ≤ 0). Derivatives of P_2 with respect to the logarithms at that point:
- log a_2: (3a_4+4r)·1 + (1+r/a_4)·6 > 0.
- log a_3: −3(3a_4+4r) + 24(1+r/a_4). For r ≤ 10/9 this is 48 − 21r > 0. For r ≥ 10/9, with s = √r, it is 3(8 + 1.4√10·s − 4s²), which is ≥ 0 exactly when s ≤ (1.4√10+√147.6)/8, i.e. r ≤ 4.293.

Both are nonnegative at the lower limit a_2 = a_3 = 1, so by convexity this is the global minimum:

  **E_2(r) = r³/(80+84r) for r ≤ 10/9; E_2(r) = r³/(40+48r+24√(10r)) for 10/9 ≤ r ≤ 4.293.** ∎

**Which extra spans are needed.** Take any rule that loads, on each side, a fixed set of positions without position 2m+1. On the beam that attains E_m (2m+1 spans per side), such a rule gives at most the Rule m moment, as even positions reduce it. Its error there is at least E_m(r). In particular, any such rule without the third span has worst error at least F(r) − 1. If the third span is added on one side only, the six-span beam of Theorem 1 gives (2Y+2X)/(2Y+X) = 1 + f/(2+f) with f = F(r) − 1: 4.3% at r = 1 and 19.1% at r = 2.

## 5. Table, E_k(r) in percent
k = 1 and 2 from the closed forms; k = 3 from (6), minimised numerically with a floating-point tangent-plane bound from convexity.

| r | k=1 | k=2 | k=3 |
|---|---|---|---|
| 1 | 9.09 | 0.610 | 0.0436 |
| 1.2 | 14.16 | 0.956 | 0.0685 |
| 1.5 | 24.11 | 1.647 | 0.1185 |
| 2 | 47.26 | 3.288 | 0.2390 |
| 3 | 120.08 | 8.559 | 0.6351 |

## 6. Dead load and load factors
Let the dead load have the same factor on all spans, let G be the factored dead-load hogging moment at S and Q the factored Rule k live-load moment. If G ≥ 0, then (G + (1+E)Q)/(G+Q) ≤ 1+E, so the bounds hold for the total. If the dead load alone gives sagging at S (G < 0), they do not carry over to the total.
