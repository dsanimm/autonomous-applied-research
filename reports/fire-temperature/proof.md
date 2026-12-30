# Proof

## Setting
Band i ∈ {4, 11} has Planck radiance P_i(T) = ∫ w_i(λ) B_λ(T) dλ, w_i ≥ 0, and every wavelength in band 4 is shorter than every wavelength in band 11 (single wavelengths allowed). Background radiances b_i = P_i(T_ib) are known. A fire at T covering fraction p gives

  r_i = (1−p) b_i + p P_i(T).  (1)

Radiances are surface-leaving. A known atmosphere L_i = τ_i r_i + U_i (τ_i > 0) is an invertible map of each channel separately, so it changes no solution count; brightness temperatures below are the ones after this correction. A *solution* of (1) has T > max(T_4b, T_11b) and 0 < p ≤ 1.

Write x = 11 µm radiance, y = 4 µm radiance, β = (b_11, b_4), C(T) = (P_11(T), P_4(T)), F = P_4 ∘ P_11⁻¹. The curve C is the graph of F. By (1) the pixel r = (r_11, r_4) lies on the segment from β to C(T), at fraction p of its length.
A point (P_11(s), P_4(t)) is above, on or below the graph exactly when t >, =, < s, because P_4 is increasing. So "T4 versus T11" says on which side of the curve a pixel or background lies.

## Lemma 1. F is strictly convex.
F'(P_11(T)) = P_4'(T)/P_11'(T), so we need this ratio strictly increasing. With u = c₂/(λT), ∂B_λ/∂T is a function of λ alone times u²eᵘ/(eᵘ−1)². Its logarithm is 2 ln u + u − 2 ln(eᵘ−1), whose u-derivative is 2/u + 1 − 2eᵘ/(eᵘ−1) = 2/u − coth(u/2). Since du/dT = −u/T,

  ∂/∂T ln(∂B_λ/∂T) = (g(u) − 2)/T, g(u) = u coth(u/2).

g'(u) = (sinh u − u)/(2 sinh²(u/2)) > 0 for u > 0, so at fixed T the right side is strictly larger at shorter λ. For a band, (ln P_i')' is the average of this quantity with positive weights w_i ∂B_λ/∂T. The band-4 average therefore exceeds the band-11 average, and (ln P_4' − ln P_11')' > 0. ∎

## Theorem 1. If T_4b ≥ T_11b, (1) has at most one solution for any r (exactly one if r was produced by a fire).
Let T₁ < T₂ both be solutions, x_j = P_11(T_j); x_b = b_11 < x₁ < x₂. Then β, C(T₁), C(T₂) lie on one line, the ray from β through r. The background is on or above the graph: b_4 ≥ F(x_b). Strict convexity gives F(x₁) < the value at x₁ of the chord from (x_b, F(x_b)) to (x₂, F(x₂)), which is ≤ the value at x₁ of the segment from β to C(T₂). So C(T₁) is strictly below that line: contradiction. T fixes p by (1). ∎

## Theorem 2. If T_4b < T_11b and the limiting tangent height at b_11 is strictly below b_4, some r have exactly two solutions, none has more, and the set is explicit.
Here T > T_11b. Let G(x) = (F(x) − b_4)/(x − x_b), x > x_b: the slope of the ray from β to the curve. G' has the sign of

  k(x) = F'(x)(x − x_b) − F(x) + b_4, k'(x) = F''(x)(x − x_b) > 0, k(x_b⁺) = b_4 − F(x_b) < 0.

(F'' may be read as the positive derivative of F', which exists because P_i are smooth.)
*k becomes positive.* −k(x) + b_4 is the height at x_b of the tangent to F at x. For single wavelengths, as T → ∞, P_i = α_i (T − a_i + O(1/T)) with a_i = c₂/(2λ_i), hence F' → L = α_4/α_11 and the tangent height tends to L x_b − α_4 (a_4 − a_11). As x_b = 2 α_11 a_11/(e^v − 1), v = c₂/(λ_11 T_11b), this limit is negative (so k > 0 eventually, for every b_4 ≥ 0) iff e^v > (λ_11+λ_4)/(λ_11−λ_4), i.e.

  T_11b < c₂ / (λ_11 ln[(λ_11+λ_4)/(λ_11−λ_4)]) ≈ 1735.7 K for 3.96/11.03 µm.  (2)

This suffices at terrestrial background temperatures. For finite bands use the stated limiting tangent condition. Selected responses are checked numerically. If the limiting height is at or above b_4, then k stays negative, G decreases strictly and no ray has two roots.
So k has one zero x* = P_11(T*). G falls strictly from +∞ to G* = G(x*) on (x_b, x*) and rises strictly towards L beyond it. A pixel with excesses Δ_i = r_i − b_i > 0 and slope ρ = Δ_4/Δ_11 has:
- ρ < G*: no root; ρ = G*: one root T*;
- G* < ρ < L: two roots, T₁ < T* < T₂;
- ρ ≥ L: one root, T₁ < T*.

The area fraction of root j is p_j = Δ_11/(x_j − x_b), so p₂ < p₁. Both are solutions iff p₁ ≤ 1. Hence the set of pixels with exactly two solutions is

  { β + p (C(T₁) − β) : 0 < p ≤ 1, T_11b < T₁ < T*, G(P_11(T₁)) < L },

with the limiting slope restriction shown above. It is nonempty with nonempty interior, since G is close to G* < L near T*. ∎

For the single wavelengths under (2), every fire has a unique solution **iff** T_4b ≥ T_11b.

## Corollary 1. Two solutions imply pixel T4 ≤ T11, with equality only when p₁ = 1.
Only the case T_4b < T_11b matters. On (x_b, x₁) G is above ρ, so the ray lies strictly below the graph before reaching C(T₁); β is also below it. The pixel lies on that part, or equals C(T₁) when p₁ = 1. ∎
So a corrected pixel with T4 > T11 has at most one solution, whatever the background.

## Corollary 2. A bound on the cooler solution under (2).
k is increasing in b_4 as well as in x, so its zero T* rises as b_4 falls. As b_4 ≥ 0, T₁ < T* ≤ T_max(T_11b), the zero for b_4 = 0. For 3.96/11.03 µm T_max is 297.5, 334.5 and 372.5 K at T_11b = 270, 300 and 330 K. No two solutions lie above T_max, so a search restricted to T > T_max finds at most one. ∎

## Emissivity form
A surface at T_s with emissivities ε_i and no reflected sky has b_i = ε_i P_i(T_s). Then T_4b ≥ T_11b iff ε_4 ≥ P_4(P_11⁻¹(ε_11 P_11(T_s)))/P_4(T_s), approximately ε_11^(λ_11/λ_4) (Wien limit). At 300 K: ε_11 = 0.98 → 0.946, 0.95 → 0.868. Reflected sky radiation changes b_i and hence these numbers.

## Limit of scope: opaque non-black fires
If the fire radiance is ε P_i(T) with the same known ε < 1 in both bands and nothing reflected, the fire curve is the graph of εF(x/ε), still convex, so the same argument applies to that curve. As F(0) = 0 and F is strictly convex, εF(x/ε) > F(x): a background with T_4b = T_11b is now below the fire curve, and two solutions can occur. The T_4b ≥ T_11b criterion is therefore for blackbody fires (or thin flames transmitting the background, where ε merges into p).
