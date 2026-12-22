# Proof

## Setting and notation

"Rest" = m ≥ 1 items with values x ∈ X = ∏[c_i, d_i], 0 ≤ c_i < d_i. "Last item" = value y ∈ [a, e], a > 0, density g, independent of x, distribution function G. (In claim.md the last item is item 3, a = c3, g = f3.)

W = set of continuous convex functions w on X with ∇w ∈ [0,1]^m almost everywhere (no sign condition). Such w are nondecreasing in each coordinate and Lipschitz. (Continuity excludes jumps at the boundary of X. A convex function with these gradients has a unique continuous version, with the same T and E[w^-].)
T(w) = E[x·∇w(x) − w(x)], linear in w. T(w+k) = T(w) − k for constants k. w^- = max(−w, 0), w^+ = max(w, 0).

By Rochet's characterisation, mechanisms for the rest correspond to w ∈ W with w ≥ 0 (w = buyer utility, ∇w = allocation), with revenue T(w). Let R = max{T(w): w ∈ W, w ≥ 0}. The maximum is attained: one may take w(c)=0; such w are uniformly bounded and equi-Lipschitz, a subsequence converges uniformly, gradients of convex functions then converge almost everywhere, and T converges by dominated convergence. Let v be a maximiser. Likewise mechanisms for all m+1 items are continuous convex U(x,y) ≥ 0 with gradient in [0,1]^{m+1}, with revenue Rev(U) = E[x·∇_xU + yU_y − U].

The *reduction* (sell the last item at a to everybody, and use an optimal mechanism for the rest) is U = v + y − a, with revenue R + E[y] − E[y − a] = R + a.

Define **Λ = inf{λ ≥ 0 : T(w) ≤ R + λE[w^-] for all w ∈ W}** (∞ if no such λ). It depends only on the rest. If finite, the inequality holds at λ = Λ.

## Theorem 1 (exact criterion)

*Let g be positive and nondecreasing, continuous at a. The rest may have any bounded joint density on X. The reduction is optimal among all (m+1)-item mechanisms if and only if a·g(a) ≥ Λ.*

**Sufficiency.** Let λ = a g(a) ≥ Λ and let U be any mechanism. Put q = 1 − U_y ∈ [0,1] and w_y(x) = U(x,y) − (y − a). Then w_y ∈ W, and w_y(x) = U(x,a) − ∫_a^y q(x,s)ds. As U(x,a) ≥ 0, w_y^-(x) ≤ ∫_a^y q(x,s)ds. Hence

Rev(U) = E_y[T(w_y) − (y−a)] + E[y] − E[yq]
 ≤ R + λ E_x E_y ∫_a^y q(x,s)ds + a − E[yq]
 = R + a + E_x ∫_a^e q(x,s) [λ(1 − G(s)) − s g(s)] ds.

As g is nondecreasing, s g(s) ≥ a g(a) = λ ≥ λ(1 − G(s)), so the bracket is ≤ 0 and Rev(U) ≤ R + a. ∎

**Necessity.** Let λ = a g(a) < Λ. Some w ∈ W has Δ := T(w) − R > λE[w^-]. (If E[w^-] = 0, then w and ∇w agree with w^+ and ∇w^+ at almost every sampled x, so T(w) = T(w^+) ≤ R and Δ ≤ 0, impossible; so E[w^-] > 0.) For t ∈ (0,1) let w_t = (1−t)v + tw ∈ W. Then T(w_t) = R + tΔ, and w_t^- ≤ t w^- because v ≥ 0. Set

U_t(x,y) = (w_t(x) + y − a)^+,

a maximum of two convex functions with gradients in [0,1]^{m+1}, hence a mechanism. Without the positive part the revenue would be T(w_t) + a = R + a + tΔ. The positive part removes the contribution
x·∇w_t + y − (w_t + y − a) = x·∇w_t − w_t + a
on N_t = {w_t(x) < 0, y < a + w_t^-(x)}. Let K = max w^-, D = Σd_i. On N_t the term −w_t is at most tK. Given x, the probability of y < a + w_t^-(x) is at most ḡ_t·t w^-(x), where ḡ_t = sup of g on [a, a+tK] → g(a). Split by x:

* v(x) = 0: ∇v = 0 at almost every such x, so x·∇w_t ≤ tD.
* v(x) > 0 and w_t(x) < 0: then 0 < v(x) < tK/(1−t); the probability of such x tends to 0 as t → 0, and there x·∇w_t ≤ D. The total is O(t)·o(1) = o(t).

So the removed revenue is at most a·g(a)·t·E[w^-] + o(t), and Rev(U_t) ≥ R + a + t(Δ − λE[w^-]) − o(t) > R + a for small t. ∎

Any mechanism that always sells the last item at price a has the form w + y − a with w ≥ 0, so it earns at most R + a. If a·g(a) < Λ, no such mechanism is optimal.

## Theorem 2 (explicit finite threshold)

*Let the rest be independent with positive, nondecreasing, C¹ densities f_i, f = ∏f_i. Put γ_i = c_i f_i(c_i), r_i = f_i(c_i)/f_i(d_i), γ = max γ_i, and assume γ < 1. Put θ = 1 − γ and K = 2Σ_{i<j} min(γ_i,γ_j)/(r_i r_j) (K = 0 if m = 1). Then*

**Λ ≤ θ^{−(m+1)} · M, M = max_{x∈X} [(m+1+K)f(x) + x·∇f(x)] / f(c + θ(x − c)).**

*So the reduction is optimal whenever a·g(a) ≥ θ^{−(m+1)}M. For uniform values of widths b_i (γ_i = c_i/b_i, r_i = 1, last item of width b) this reads a/b ≥ (m+1+2Σ_{i<j}min(γ_i,γ_j))/(1−γ)^{m+1}.*

**Lemma A.** *Let D ⊂ X be convex, contain c, and be down-closed (x ∈ D, x' ≤ x, x' ∈ X imply x' ∈ D). Let a_i be the probability, under ∏_{l≠i}f_l, of {x_{−i} : (c_i, x_{−i}) ∈ D}, and P(D) the probability under f. Then P(D) ≥ ½ r_i r_j a_i a_j for i ≠ j.*

Proof. Fix the other m−2 coordinates z. If the slice D^z in the (x_i,x_j)-plane is nonempty it is convex, down-closed and contains (c_i,c_j). Let s_i(z), s_j(z) be the lengths of its intersections with the edges {x_j = c_j} and {x_i = c_i} (both 0 if the slice is empty). It contains, up to boundary, the triangle with these legs, whose probability is at least ½ s_i s_j f_i(c_i) f_j(c_j), since densities are nondecreasing. Also F_i(c_i+s_i) ≤ s_i f_i(d_i), so P(D^z) ≥ ½ r_i r_j F_i(c_i+s_i(z)) F_j(c_j+s_j(z)). As D is down-closed, s_i(z) and s_j(z) are nonincreasing in each coordinate of z. The coordinates of z are independent, so Harris' (Chebyshev's) inequality gives E_z[F_iF_j] ≥ E_z[F_i]·E_z[F_j]. Finally E_z[F_j(c_j+s_j(z))] = a_i and E_z[F_i(c_i+s_i(z))] = a_j. ∎

**Lemma B.** *For D as in Lemma A, Σγ_i a_i ≤ γ + K·P(D).*

Proof. By Lemma A, K·P(D) ≥ Σ_{i<j}min(γ_i,γ_j)a_i a_j. The function Φ(a) = Σγ_ia_i − Σ_{i<j}min(γ_i,γ_j)a_ia_j is affine in each a_i separately, so its maximum over [0,1]^m is at a vertex, i.e. at the indicator of some S. If S is empty Φ = 0. Otherwise order γ_(1) ≥ … ≥ γ_(s) in S; then Φ = Σ_jγ_(j) − Σ_j(j−1)γ_(j) = γ_(1) + Σ_{j≥2}(2−j)γ_(j) ≤ γ. ∎

**Proof of Theorem 2.** Let w ∈ W. If w(c) ≥ 0 then w ≥ 0 and T(w) ≤ R. Otherwise let k = −w(c) > 0, τ = γk/θ ≥ 0, χ = (τ − w)^+.

*Step 1: split.* w = (w−τ)^+ + min(w,τ) and min(w,τ) = τ − χ. The function (w−τ)^+ is in W and nonnegative, so T((w−τ)^+) ≤ R. As T is linear on Lipschitz functions, T(w) ≤ R + T(τ−χ) = R − τ − T(χ).

*Step 2: integrate by parts.* The divergence theorem for χ f x on X gives
E[x·∇χ] = Σ d_i∫_{x_i=d_i}χf − Σ c_i∫_{x_i=c_i}χf − ∫_Xχ(mf + x·∇f)dx.
Dropping the nonpositive upper-face terms,
−T(χ) = E[χ − x·∇χ] ≤ ∫_Xχ((m+1)f + x·∇f)dx + Σγ_i∫χ(c_i,x_{−i})∏_{l≠i}f_l dx_{−i}.

*Step 3: lower faces.* As w is nondecreasing, max χ = χ(c) = τ + k = k/θ. For 0 ≤ u < χ(c) the set D_u = {χ > u} = {w < τ − u} is convex, down-closed and contains c. Apply Lemma B to D_u and integrate over u ∈ [0, χ(c)]: the lower-face sum is at most γχ(c) + K∫χf. Since γχ(c) = γk/θ = τ, this cancels the −τ of Step 1:
T(w) ≤ R + ∫_Xχ[(m+1+K)f + x·∇f]dx.

*Step 4: compare with w^-.* For x ∈ X let p(x) = c + θ(x−c) ∈ X. If χ(x) > 0 then w(x) = τ − χ(x), and by convexity
w(p(x)) ≤ θw(x) + (1−θ)w(c) = θτ − θχ(x) − γk = −θχ(x).
So w^-(p(x)) ≥ θχ(x) for all x. Changing variables,
E[w^-] ≥ ∫_{p(X)}w^-f = θ^m∫_Xw^-(p(x))f(p(x))dx ≥ θ^{m+1}∫_Xχ(x)f(p(x))dx ≥ (θ^{m+1}/M)∫_Xχ[(m+1+K)f + x·∇f]dx.

Together, T(w) ≤ R + θ^{−(m+1)}M·E[w^-]. ∎

## Theorem 3 (lower bound and failure)

*(a) For every optimal rest mechanism v, Λ ≥ 1/P(v = 0), and Λ = ∞ if P(v = 0) = 0.*
*(b) (Failure.) Suppose m ≥ 2 and some rest item i, independent of the others with positive nondecreasing continuous density, satisfies c_if_i(c_i) ≥ Λ(rest without i). Then Λ = ∞: the reduction for the last item is suboptimal for every a and every g.*

Proof. (a) For ε > 0, w = v − ε has T(w) = R + ε and E[w^-] ≤ εP(v < ε), so Λ ≥ 1/P(v < ε). Let ε → 0. (b) By Theorem 1 applied to the rest, v = v' + x_i − c_i is an optimal rest mechanism. It vanishes only where x_i = c_i, a null set. Use (a), then Theorem 1. ∎

## Consequences

1. **Uniform, c1 = c2 = 0, unit widths: the threshold is exactly 3.** Theorem 2 gives Λ ≤ 3. The known optimal mechanism (Manelli–Vincent 2006) charges 2/3 for one item and (4−√2)/3 for both; its zero-utility set is the square [0,2/3]² minus a right triangle with legs √2/3, of area 4/9 − 1/9 = 1/3. So Λ ≥ 3 by Theorem 3(a).
2. **One remaining uniform item on [c, c+1], 0 ≤ c < 1: Λ = 2/(1−c)².** Theorem 2 gives ≤. For ≥, let p = (1+c)/2 be the monopoly price and h = p − c = (1−c)/2 ≤ 1/2, so R = p² and R − c = h². For small k > 0 take s = k/(2h²) and w(x) = s(x−c) − k + (1−s)(x−p)^+ ∈ W. Then T(w) = sc + k + (1−s)R, so T(w) − R = k − sh² = k/2. Also w < 0 exactly for x < c + k/s = c + 2h² ≤ p, so E[w^-] = k²/(2s) = kh². The ratio is 1/(2h²) = 2/(1−c)². This is the known two-item uniform threshold.
3. **Uniform, c1 ≥ 2, c2 = 0, unit widths: Λ = ∞.** By item 2 with c = 0, Λ(item 2) = 2 ≤ c1, so Theorem 3(b) applies. Directly, for c1 = 5/2 and any a, U = (x1 − 5/2 + (x2 − 1/2)^+ − ε + y − a)^+ with ε = 1/(a+3) earns more than the reduction (exact arithmetic in verify.py).
