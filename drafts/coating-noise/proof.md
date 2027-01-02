# Proofs

## 0. Model
Layers j = 1..m, front (incident medium, index n0) to back (substrate, index ns). Layer j has real index n_j > 0, thickness d_j ≥ 0 (in units of the vacuum wavelength) and is made of one of finitely many materials (n, c), c > 0 being its noise per unit d. Noise φ = Σ c_j d_j. For two materials, c_L = 1, c_H = γ. Normal incidence, no absorption. T is the power transmittance. Put x = 2π × depth; the field E obeys E'' = −n² E, with E and p = E' continuous.

**Lemma 1.** For every stack, T = sech²(ln σ), where σ ≥ 1 is the maximum, over nonzero real solutions, of
|(E,p)|_back,ns / |(E,p)|_front,n0, with |(E,p)|²_q := q E² + p²/q.

*Proof.* Let A be the real matrix, det A = 1, taking (E,p) at the back to (E,p) at the front. In the substrate the wave is τ(1, i ns); in front E = (E₀ + p₀/(i n0))/2 is the incident amplitude, set to 1. Thus 2/τ = (a11 + (ns/n0) a22) + i(ns a12 − a21/n0), and T = (ns/n0)|τ|² = 4 n0 ns / [(n0 a11 + ns a22)² + (n0 ns a12 − a21)²]. Let D_q = diag(q^{-1/2}, q^{1/2}) and B = D_{n0}^{-1} A D_{ns}, det B = 1. Its entries are b11 = (n0/ns)^{1/2} a11, b22 = (ns/n0)^{1/2} a22, b12 = (n0 ns)^{1/2} a12, b21 = (n0 ns)^{-1/2} a21. So T = 4/[(b11+b22)² + (b12−b21)²] = 4/(‖B‖_F² + 2 det B) = 4/(σ² + σ^{-2} + 2) = 4/(σ+1/σ)², where σ, 1/σ are the singular values of B. Since |v|_q = |D_q^{-1} v| (Euclidean), σ = ‖B^{-1}‖ is the stated maximum. ∎

**Angles.** Write E = r cos θ, p = −r sin θ. In a layer of index n,
 dθ/dx = q_n(θ) := sin²θ + n² cos²θ > 0,  d ln r/dx = (n²−1) sin θ cos θ.   (1)
So θ increases in every material and can replace depth as the independent variable. Let E_q(θ) = ½ ln(q cos²θ + sin²θ/q), so ln|(E,p)|_q = ln r + E_q(θ). For λ ≥ 0 define
 g_{n,c}(θ) = [(n²−1) sin θ cos θ − λc/2π] / q_n(θ),  g_λ = max over materials of g_{n,c}.
All are π-periodic and continuous. Along any stack and any real solution, running from θ_f to θ_b ≥ θ_f,
 ln(|·|_back,ns/|·|_front,n0) − λφ = ∫_{θ_f}^{θ_b} g_{n(θ),c(θ)} dθ + E_ns(θ_b) − E_n0(θ_f) ≤ W_λ(θ_b) − W_λ(θ_f) + E_ns(θ_b) − E_n0(θ_f),   (2)
with W_λ(θ) = ∫_0^θ g_λ. Equality holds iff the material used at (almost) every θ attains the maximum.

## 1. The bound
G(λ) = ∫_0^π g_λ dθ is continuous, strictly decreasing, and → −∞. If two indices differ, G(0) > 0: ∫_0^π (n²−1) sin cos/q_n = 0 for each n, while two of the integrands differ, so the integral of the maximum is positive. So there is a unique λ* > 0 with G(λ*) = 0, and W := W_{λ*} is π-periodic, hence bounded.

**Theorem 1.** Let S = max_θ [W + E_ns] − min_θ [W + E_n0]. For every stack
 ln σ ≤ λ*φ + S,  i.e. T ≥ sech²(λ*φ + S) ≥ e^{−2S} e^{−kφ}, k := 2λ*;  φ ≥ [arcosh(T^{-1/2}) − S]/λ*.
Equality in the first two is attained by infinitely many stacks, whose noises form an arithmetic progression.

*Proof.* (2) at λ* for the maximising solution gives the bound, as sech² decreases on [0,∞) and ln σ ≥ 0. cosh x ≤ e^x for x ≥ 0 gives the exponential form (S ≥ 0 by taking φ = 0). Let θ_b*, θ_f* attain the max and min. For each integer N with θ_b* + Nπ ≥ θ_f*, use at every θ in [θ_f*, θ_b*+Nπ] the maximising material (finitely many switches, since two g's agree at no more than two angles per period, see (3)). This is a finite stack. Equality holds in (2) for this solution, so ln σ ≥ λ*φ + S, and the bound gives equality. Each further half-turn adds the same layers and the same noise. ∎

As φ → ∞ along these stacks T e^{kφ} → 4e^{−2S}; so neither k nor the asymptotic constant 4e^{−2S} can be improved.

**Two materials: closed form.** A direct subtraction gives
 g_H − g_L = { (nH²−nL²) sin θ cos θ − (λ/2π)[(γ−1) sin²θ + (γ nL² − nH²) cos²θ] } / (q_H q_L).   (3)
With t = tan θ, μ = λ/2π the numerator vanishes at the roots t1 < t2 of
 μ(γ−1) t² − (nH²−nL²) t + μ(γ nL² − nH²) = 0,   (4)
and, for γ > 1, H is used for t1 < t < t2 and L otherwise. If the roots were absent (or double) at λ*, one material (n,c) would be maximal at every θ and G(λ*) = −(λ*c/2π)∫_0^π dθ/q_n = −λ*c/(2n) < 0, a contradiction; so they exist. So one half-turn is exactly one L/H doublet. Since ln|E| = ln r + ln|cos θ|, one has d(ln|E| − λφ)/dt = −(t+μc)/(t²+n²). The logarithmic parts telescope around the period, and G(λ*) = 0 reads
 ½ ln[ (t2²+nL²)(t1²+nH²) / ((t1²+nL²)(t2²+nH²)) ] = μ[ γδ_H/nH + δ_L/nL ],
 δ_H = arctan(t2/nH) − arctan(t1/nH), δ_L = π − arctan(t2/nL) + arctan(t1/nL).   (5)
The layer phases 2πnd are δ_H, δ_L. (4) and (5) fix λ*.

**k is the best-doublet rate, and no cell beats it.** For a periodic stack with cell matrix M and cell noise φ_c, T decays as exp(−2N arcosh(|tr M|/2)). Theorem 1 gives 2 arcosh(|tr M|/2)/φ_c ≤ k for every cell with any number of layers. For the doublet (5), the solution starting at a switch angle returns to the same direction after θ advances by π, multiplied by −e^{λ*φ_c}; so e^{λ*φ_c} is the modulus of an eigenvalue and equality holds. Hence k = max over doublets of 2 arcosh(|tr M|/2)/φ_c.

Layers may be arbitrarily thin, and the bound is uniform, so it also covers sub-wavelength layered mixtures as limits.

**End angles.** S needs the extrema of W + E_q over one period. At an interior extremum inside material (n,c), (t+μc)/(t²+n²) = t/(t²+q²), i.e. μc t² − (n²−q²)t + μc q² = 0. So the extrema lie among these roots and the roots of (4): a finite list.

*Numbers* (nH = 2.10, nL = ns = 1.45, n0 = 1, γ = 9.5): λ* = 0.329859, k = 0.659719, t1 = tan 0.365217, t2 = tan 1.364927, doublet d_L = 0.23299, d_H = 0.07408, θ_f* = 0.047690 (in L), θ_b* = 1.332451 (in H), S = 0.254688, 4e^{−2S} = 2.40348.

## 2. Exact minimum noise at given T and structure of optimal stacks
Fix reference angles α_f, α_b. Shifting θ by a multiple of π, every stack's maximising solution has θ_f ∈ [α_f, α_f+π) and θ_b ∈ [α_b+Nπ, α_b+(N+1)π) for one integer N. With A_λ = W_λ+E_ns, B_λ = W_λ+E_n0 and W_λ(θ+π) = W_λ(θ)+G(λ), (2) gives for a stack with transmittance ≤ T0, L0 = arcosh(T0^{-1/2}), and every λ > 0:
 φ ≥ f_N(λ) := [ L0 − N G(λ) − max_{[α_b,α_b+π]} A_λ + min_{[α_f,α_f+π]} B_λ ]/λ.   (6)
So the minimum noise is ≥ min_N max_λ f_N(λ). If at some λ the stack built from the extremal angles as in Theorem 1 has transmittance exactly T0, its noise equals f_N(λ): that stack is optimal in class N.
Only three N need be computed. If λ_+ > λ*, then G(λ_+) < 0 and f_N(λ_+) ≥ f_{N0+1}(λ_+) for all N ≥ N0+1. If λ_- < λ*, then f_N(λ_-) ≥ f_{N0−1}(λ_-) for all N ≤ N0−1.

*Results* (same parameters; α_b = 0.37, α_f = 0.05−π/2; `recheck.py` repeats the evaluation with 40 digits, not with interval arithmetic):

| T0 | N0 | minimum noise | envelope of Thm 1 |
|---|---|---|---|
| 6e-3 | 9 | 9.0797 | 9.0795 |
| 1e-4 | 16 | 15.3004 | 15.2902 |
| 6e-5 | 16 | 16.0766 | 16.0645 |
| 1e-5 | 19 | 18.7863 | 18.7805 |
| 6e-6 | 20 | 19.5559 | 19.5548 |

In each row the values at N0 ± 1 are larger, attained on the correct side of λ*, and an explicit stack reaches the minimum.

**Theorem 2 (structure).** Let nH > nL and γ > (nH/nL)². For every stack there is a stack with no more noise and no larger T which, between its first and last layers, strictly alternates H and L, with all those H layers equal and all those L layers equal.

*Proof.* Take the maximising solution and its θ_f, θ_b, and keep these fixed. Under the hypothesis, moving from L to H at angle θ changes the noise density by h = [(γ−1) sin²θ + (γnL²−nH²) cos²θ]/(2πq_Hq_L) > 0 and the gain density by a = (nH²−nL²) sin θ cos θ/(q_Hq_L). Let ρ = a/h. Its level sets are finite on bounded intervals (a quadratic in t whose t-coefficient is nonzero). Consider the threshold stacks "H where ρ > λ, L where ρ < λ" on [θ_f,θ_b]. Their noise is continuous in λ and runs from the all-H to the all-L value, so some λ gives exactly the original noise. For it, with u, u' ∈ {0,1} the indicators of H in the threshold and original stacks, ∫(u−u')a = ∫(u−u')(a−λh) ≥ 0. So the gain of this solution, hence σ, is no smaller and T no larger. If this λ < 0, use λ = 0 instead: it maximises the gain density pointwise, and it uses H on a smaller set, so its noise is lower. So λ ≥ 0. By (4) the set ρ > λ is, in each half-turn, one interval with fixed ends (or empty). So every layer fully traversed between θ_f and θ_b has the same phase as the others of its material; only the first and last can be cut short. ∎
The family is indexed by (λ,θ_f,θ_b); the search for an optimum is three-dimensional for any number of layers.

## 3. The fitted line
Pierro et al. conjecture that the line below, at γe = 7.9, is a lower bound for all tradeoff curves with T ≤ 0.1 and above the Koppelmann (absorption) limit, about 1e-7 for their parameters. The model here is lossless, so statements below 1e-7 concern the formula and not their conjecture.
The line (their eq. 20) is ln T = ln(4/nL) − [2nH + 8 nL nH φ] ln(nH/nL)/(nL γe + nH). Its slope has size s(γe) = 8 nL nH ln(nH/nL)/(nL γe+nH).
(a) s = k at γe = 7.9834.
(b) *Counterexample.* The Theorem-1 stack with N = 5 (12 layers from the front: L 0.0247, then (H 0.0741, L 0.2330) five times, H 0.0696) has φ = 5.3698, T = 0.06720. The line at γe = 7.9 gives 0.06896 there; at every γe in [7.85, 7.95] it is above 0.0672. So the line is not a lower bound throughout T ≤ 0.1. The stack with N = 6 (T = 0.0368) violates it by 0.5%. In their format, which starts with a high-index layer, the N = 5 stack is a 13-layer design whose first layer has zero thickness; T is continuous in the thicknesses, so a sufficiently thin first layer also violates the line.
(c) For γe = 7.9, line/bound has log-derivative −s + 2λ* tanh(λ*φ+S) < 0, so it crosses 1 once, at φ = 6.574, T = 0.0309. For smaller T the line is a valid lower bound, but the ratio tends to 0 as T → 0, so it is not tight.
(d) For γe ≥ 7.9834, s ≤ k. The line exceeds the attained transmittances for all large N: at equal slopes the limiting ratio is 1.0244 > 1 (already reached to four decimals at T = 6.6e-6 and 3.0e-7), and for smaller s it diverges. So no single γe makes the one-parameter line both valid at small T and asymptotically tight.

## 4. A third material (claim2)
Theorem 1 holds for any finite set of materials. Let μ = λ*/2π belong to a given finite set with costs c_j > 0 and at least two different indices n_j (otherwise λ* does not exist, by the sign of G(0) in Section 1), and add a material (n,c).

**Theorem 3.** The best rate k strictly increases iff c < c*(n), and otherwise is unchanged, where
 c*(n) = sup_{t∈ℝ} min_j { c_j + (n² − n_j²)(t/μ + c_j)/(t² + n_j²) }.

*Proof.* With dθ = dt/(1+t²) and ln r = ln|E| − ln|cos θ|, g_{n,c}(θ) = (1+t²)[−(t+μc)/(t²+n²) + t/(1+t²)], so at each t the ordering of the g's is that of −(t+μc)/(t²+n²). The new material is strictly above every old one at t iff (t+μc)/(t²+n²) < (t+μc_j)/(t²+n_j²) for all j. Solved for c, this is c < the minimum in braces. If c < c*(n), this holds at some t, hence on an open set by continuity, so G(λ*) becomes positive and the zero of G moves up strictly. If c ≥ c*(n), then g_{λ*} is unchanged at every finite t, hence everywhere by continuity, so G(λ*) = 0 and λ* is unchanged. ∎

By Theorem 1 this compares suprema over all sequences of the enlarged and the original sets, and not only over a chosen cell type.
