# A sufficient condition for at most one exact solution, and equivalence of the three transmissivity formulas

## Model
Divide brightness temperatures by the soil temperature Ts (= canopy temperature Tc; see step 6 otherwise). For p = H, V, with rough-soil reflectivity r_p, transmissivity 0 < γ ≤ 1, albedo 0 ≤ ω < 1, a = 1−ω:

t_p = (1−r_p)γ + a(1−γ) + a(1−γ) r_p γ.   (1)

Roughness (Q-h model): r_H = s[(1−Q)R_H + Q R_V], r_V = s[(1−Q)R_V + Q R_H], 0 < s ≤ 1, 0 ≤ Q < 1/2, with s, Q, ω, γ the same in both polarisations. In the h-form s = exp(−h cosⁿθ). R_H, R_V are Fresnel reflectivities at incidence θ in (0°, 90°).

Rearranging (1), with g(γ) = γ(ω + aγ) and E_p = 1 − t_p:

E_p = ω(1−γ) + r_p g(γ).   (2)

(Coefficient of r_p in t_p: −γ[1 − a(1−γ)] = −γ(ω+aγ). Remainder: 1 − γ − a(1−γ) = ω(1−γ).)

## Theorem
Let the soil states lie on a curve, indexed by moisture, along which
 (i) R_V/R_H is strictly increasing and < 1, and
 (ii) (1−R_V)/(1−R_H) is strictly increasing.
If (state 1, γ1) and (state 2, γ2) are two different solutions of (1) for the same (t_H, t_V), then

γ1 + γ2 < B, where B = ω/(1−ω) · (1/s − 1).   (3)

Hence: smooth soil (s = 1) or ω = 0: never two solutions. Otherwise a solution with γ ≥ B is the only solution at any γ, and at most one solution has γ ≥ B/2.

**Proof.**
Step 1 (mixing). Put R'_H = (1−Q)R_H + Q R_V and R'_V likewise. Then R'_V/R'_H = φ(R_V/R_H) and (1−R'_V)/(1−R'_H) = φ((1−R_V)/(1−R_H)), where φ(x) = ((1−Q)x+Q)/((1−Q)+Qx) has derivative (1−2Q)/((1−Q)+Qx)² > 0. (The second uses 1−R'_V = (1−Q)(1−R_V)+Q(1−R_H).) Also φ(x) < 1 for x < 1. So (i), (ii) hold for R'. Drop the primes; r_p = sR_p.

Step 2. If γ1 = γ2, (2) gives r_p equal at both states, so R_V/R_H is equal and by (i) the states are equal. So let γ1 < γ2. Write A = g(γ1) > 0, G = g(γ2) > 0, and let R_pj be the reflectivity at state j. Equality of (2) gives, for both p,

R_p2 G = R_p1 A + C, C = ω(γ2−γ1)/s ≥ 0.   (4)

Step 3. By (4), R_V2/R_H2 = (R_V1 A + C)/(R_H1 A + C) ≥ R_V1/R_H1, because R_V1 < R_H1 and C ≥ 0. If C > 0 the inequality is strict and by (i) state 2 is the wetter one. If C = 0 (ω = 0) the ratios are equal, so the states are equal, and then (4) gives G = A. For ω = 0, g = γ², so γ1 = γ2: contradiction. So ω > 0 and state 2 is wetter.

Step 4. Subtract (4) from G: with e_p = 1 − R_p,

e_p2 G = e_p1 A + K, K = G − A − C.   (5)

Here G − A = (γ2−γ1)[ω + a(γ1+γ2)], so K = (γ2−γ1)[ω + a(γ1+γ2) − ω/s].

Step 5. Suppose K ≥ 0. Since e_V1 > e_H1 > 0 (from R_V1 < R_H1 < 1), (5) gives e_V2/e_H2 = (e_V1 A + K)/(e_H1 A + K) ≤ e_V1/e_H1. But state 2 is strictly wetter, so (ii) gives e_V2/e_H2 > e_V1/e_H1: contradiction. So K < 0, i.e. a(γ1+γ2) < ω(1/s − 1), which is (3). ∎

## Conditions (i) and (ii) for real soils
Let c = cosθ, S = sin²θ, q = √(ε − S) (Re q > 0), n = |q|, and ψ = |arg q| < 90° the loss angle. Since ε = q² + S and 1 − c² = S,

εc − q = (q−c)(cq−S), εc + q = (q+c)(cq+S)

(expand: cq² − Sq − c²q + cS = cq² − q + cS = c(q²+S) − q; the other likewise). So

R_H = |q−c|²/|q+c|², R_V = R_H · |cq−S|²/|cq+S|².

**(i).** R_V/R_H = (P−X)/(P+X), P = c²n² + S², X = 2cS n cosψ. It is < 1, and decreasing in X/P = 2cS cosψ · n/(c²n²+S²). n/(c²n²+S²) decreases in n for cn > S. So R_V/R_H increases when n increases and ψ does not decrease, provided cn > S. For real ε this proviso is ε > tan²θ (above the Brewster value).

**(ii).** 1 − R_H = 4c n cosψ/|q+c|². 1 − R_V = 4c Re(ε̄ q)/|εc+q|² and Re(ε̄q) = Re(n² q̄ + S q) = n cosψ (n²+S). So

(1−R_V)/(1−R_H) = (n²+S)/(c²n² + 2cS n cosψ + S²).

It is nondecreasing in ψ. Its n-derivative has the sign of
2n(c²n²+2cSn cosψ+S²) − (n²+S)(2c²n + 2cS cosψ) = 2S[ c cosψ (n² − S) − n(c² − S) ].   (6)
For real ε (ψ = 0) the bracket is (n − c)(cn + S) > 0 for every ε > 1. For lossy soil the bracket is positive if n² > S and either θ ≥ 45° or cosψ > n(c²−S)/(c(n²−S)).

**Corollary A (loss-free soil).** For every θ, (i) and (ii) hold on ε > max(1, tan²θ). The theorem applies with no numerical input.

**Corollary B (lossy soil).** They hold on any soil curve where |ε − sin²θ| strictly increases with moisture, the loss angle of ε − sin²θ does not decrease, cn > S, and (6) is positive. If the loss angle decreases somewhere, (i) and (ii) must be checked directly on the curve (done numerically in verify.py; this part is not a proof).

## The three published formulas
Let e_p = 1 − r_p (rough emissivity), D = e_V − e_H > 0, Σ = e_V + e_H, d = t_V − t_H, σ = t_V + t_H. Difference and sum of (1):

d = D g(γ),  (7)   σ = Σ g(γ) + 2a(1−γ²).  (8)

- Pan: positive root of (7), aγ² + ωγ − d/D = 0. It has exactly one positive root when d > 0.
- New: eliminate g between (7) and (8): σD − Σd = 2a(1−γ²)D.  (9)  This gives γ² = 1 + (e_H t_V − e_V t_H)/(aD).
- Meesters: eliminate the scale by taking d/σ. With k = 1/γ and α = ½(Dσ/d − Σ): k² − (αω/a)k − (α+1) = 0. Since Dσ/d > 0 and Σ < 2, α + 1 > 0, so there is exactly one positive root, which is the published expression.

**Proposition.** (a) At an exact solution all three return the same γ. (b) Conversely, if any two of them return the same γ in (0,1) at some soil state, then that state and γ solve (1) exactly.
Proof. (a) An exact solution satisfies (7) and (8), hence all three relations, and each has a unique positive root. (b) Pan & New: (7) in (9) gives (8). Pan & Meesters: d = Dg and d/σ = Dg/(Σg + 2a(1−γ²)) give (8). New & Meesters: Meesters says dΣg + 2a(1−γ²)d = σDg, so g(σD − Σd) = 2a(1−γ²)d; with (9), 2a(1−γ²)Dg = 2a(1−γ²)d; as γ < 1, (7) holds, then (9) gives (8). (7) and (8) are equivalent to (1) for both polarisations. ∎

If any pair has γ ≥ B and is exact, all distinct pairs are inexact. The formula identities alone do not bound multiplicity at different soil states below B.

## Step 6: unequal known temperatures
If Tc ≠ Ts, dividing by Ts turns (1) into the same equation with a replaced by (1−ω)Tc/Ts, i.e. ω replaced by ω' = 1 − (1−ω)Tc/Ts. Everything holds for 0 ≤ ω' < 1, i.e. (1−ω)Tc ≤ Ts. For ω' < 0 the sign of C flips and the theorem fails; see below.

## Examples beyond the guarantee

The following numerical pairs are rounded. The first and third are numerical root checks. The second follows from an algebraic identity.
1. Below B: θ = 55°, ω = 0.1, h = 3.2, n = 2, Q = 0.1 (inside the article's parameter box), loam at 10.65 GHz: (moisture, γ) = (0.450, 0.01200) and (0.479, 0.01208) agree to the precision of the underlying calculation.
2. ε < tan²θ: if c²q1q2 = S², then |cq−S|/(cq+S) is equal at both states. For ω = 0, s = 1, θ = 65°: (ε = 3, γ = 0.9) and (ε = 7.371, γ = 0.697) agree to the precision of the underlying calculation.
3. Canopy too warm: ω = 0, Tc − Ts = 6 K (Ts = 290 K), θ = 40°, 1.4 GHz, h = 0.3: (0.030, 0.300) and (0.052, 0.277) agree to the precision of the underlying calculation.
