# Stabilizing compression in a surface step

* **Keep the moving-domain Stokes solve.** A bounded correction to the *increment* has a sharp leading multiplier for the short ripples in proof.md §1, with equality undecided. It need not diffuse long wavelengths at a rate calibrated on tiny waves. No all-pairs result.
* **For a well-posed single step**, hold the geometry fixed in the Stokes solve, couple the load to the new elevation and treat transport as below. This gives an all-trial-pairs inequality even at zero slope. The price is lagging part of the shape response. This is the stronger solvability result.

Both change the operator in [Bueler v4, (4.4), (4.6)–(4.10)](https://arxiv.org/pdf/2408.06470v4#page=12). Neither resolves Conjecture 4.2, gives stability over many steps, or establishes priority. Compare [the FSSA and subtraction-FSSA paper, §§3–4](https://gmd.copernicus.org/articles/19/2333/2026/gmd-19-2333-2026.html), especially (14)–(15) and (18)–(19). Implicit gravity and displacement feedback have precedents. Below the load pairs the actual trial elevation increment with **normal test flux** on a fixed graph. There is also a separate correction for horizontal compression. No equivalence to that solver is assumed.

## 1. A correction that keeps the full Stokes solve

Use proof.md notation. Fix an old surface a and write w=s−a, λ=1−ε and κ=εΓη₀⁵. For now keep Φ^ε, including the constant-thickness SIA term. Choose a bounded connected Lipschitz patch B strictly inside old ice, a horizontal field W in W¹˒∞ on B with zero normal trace, d=div W, c=(−d/2)₊. Take the old horizontal surface velocity cut off inside B when regular there. Write Πf=f−avg_B f on B. Use

    R(w,v) = ∫_B c Πw Πv,
    A_a(s)[v] = Φ^ε(s)[v] + λ β R(s−a,v),     β ≥ 0.                 (1)

This is one operator per old surface, with B,W fixed for **all** trials. Disjoint patches can be summed. R has L² operator norm at most ‖c‖∞, units of inverse time. Its density Π(c Πw) has zero integral even for a varying rate. It vanishes for uniform increments on B. Multiplication by c alone leaks mass. R is redistribution within B, not pointwise local. If a flux is desired, solve −Δψ=Π(c Πw) on B with zero normal derivative and mean zero. Testing gives R=∫_B ∇ψ·∇v, hence extra flux −λβ∇ψ with zero boundary flux. The weak solution follows by Poincaré on B. Evaluation only needs weighted products and patch integrals.

**Short-ripple threshold.** Assume Theorem A at a. Let B contain x₀ inside the flat patch and take W equal to the true horizontal trace on a neighborhood of x₀. H2 gives this regularity there. Use its eigenvector direction, ω=f cos(k e·x) with a nonzero smooth envelope supported within radius ρ of x₀. For each fixed k take the limit t→0 first for the pairing between a+tω and a divided by λt². It is

    Q(ω)+β R(ω,ω)
      = (1−β) ∫ d ω²/2 − ∫ u'₃ ω + o_k(1).

Indeed d≤−m₀<0 on the support for small ρ. The mean of ω decays faster than any power of k by integration by parts, so replacing Πω by ω costs o_k(1) for fixed envelope. The SIA term vanishes in the t limit. By the **absolute** estimate preceding (1.10) of proof.md the limsup of the absolute Stokes remainder is at most C₂ ρ^(1/4) ‖f‖₂². The first term tends to (1−β)∫d f²/4. For any β≠1 first take C₂ ρ^(1/4)<|1−β|m₀/8, then k large, then t sufficiently small. The sign is strictly negative for β<1 and strictly positive for β>1. At β=1 the leading compression cancels, with no sign conclusion. This is a threshold for those packets and that order of limits. It is neither a uniform frequency estimate nor a bound on all perturbations. In particular there is no evidence that the remaining stress term is always favorable.

If W is inaccurate, replace (1−β)d/2 on the support by div U/2+βc. Its strict sign with a uniform gap is what matters. A missed compressive patch retains the obstruction for every β. For example, with a second compressive point outside the closure of B, all its sufficiently localized tests have R=0. Using R with a coefficient tending to zero as the step shrinks also loses the spatial protection. At fixed β its value already scales with the increment. There is no need to shrink β for consistency.

## 2. A monotone alternative on the old ice

Take a bounded Lipschitz map in one or two horizontal dimensions, K and b as in proof.md §0, a∈K. For this step assume a Lipschitz old graph with Lipschitz ice domain Λ_a and Korn–Poincaré on the no-slip space V at p=4/3. For example take finitely many Lipschitz components each with a bed portion of positive area. Exclude unqualified cusp estimates. Empty ice uses zero bulk response and no transport. The new s can be **any** member of K. It need not have the same footprint. Define u_s on Λ_a by

    ∫ S(Du_s):Dφ = −g₀ ∫ ∇s·φ_h,      φ∈V,
    M_a(s)[v] = −∫ ∇v·(u_s)_h,                                      (2)

with both right sides integrated over old ice, extending horizontal functions vertically. No slip, incompressibility and the regularized nonlinear Glen law are unchanged. At s=a, ∫∇a·φ_h=∫φ₃ by integrating div((z−a)φ). The extra loading relative to gravity is −g₀∫(s−a) φ·n_a dx on the old top, by the same divergence identity as (4.4). Thus in the gravity formulation the trial traction changes. At the anchor it is free again and M_a(a)=Φ(a). Formula (2) is also valid with just the volume pairing, by Hölder and approximation. The pressure is immaterial on V.

For fixed a the energy minimized in proof.md §0 now has linear term g₀∫∇s·u_h, bounded by g₀‖a−b‖∞^(1/4)‖∇s‖₄‖u‖ₚ. Coercive p-growth, weak lower semicontinuity and strict convexity give a unique velocity and bounded W¹˒ᵖ norm on bounded trial sets. For r,s∈K set z=s−r, e=u_s−u_r. Subtract and test with e:

    g₀ (M_a(s)−M_a(r))[z] = ∫ (S(Du_s)−S(Du_r)):De ≥ 0.            (3)

This costs no strain ceiling. For continuity put F=√μ₀+|Du_s|+|Du_r|. The right side dominates 2ν_p(p−1)∫ F^(p−2)|De|² by integrating DS. Hölder gives ‖De‖ₚ² ≤ ‖F‖ₚ^(2−p)∫ F^(p−2)|De|². The other side is bounded by a constant times ‖∇z‖₄ ‖De‖ₚ by Korn–Poincaré. Thus M_a is Lipschitz on bounded sets into X′, X=W¹˒⁴, with constants depending on the old domain. The same argument works on a fixed conforming solenoidal subspace. It does not justify an arbitrary discretization or quadrature.

On the flat patch the gravity part of the first variation (1.5) is precisely the incremental forcing in (2). Moving the integration ceiling in q contributes the additional transport flux U w. Keeping just (2) drops this transport and the tangential stress forcing in (1.4). To retain transport on the selected patch use

    T(w,v) = −∫_B W Πw·∇v + R(w,v),
    T(z,z) = ∫_B (d/2)₊ |Πz|² ≥ 0.                                (4)

The identity follows by parts since W·n=0. This retains advection of fluctuations and the expansive part of the quadratic form. It discards transport of the patch mean and cancels compression. In particular it does not recover the full shape derivative. It has zero action on a constant test, and T(0,v)=0. With a nonzero normal trace a boundary term −∫∂B W·n |Πz|²/2 would remain. Projecting only the reaction fails even with zero normal trace, as checked below. T=0 is allowed when the surface velocity cannot be differentiated reliably.

Write L₄(f)[v]=∫|∇f|²∇f·∇v on the map. Two choices of fixed shift h and constants λ,κ>0 give

    B_a(s) = λ [M_a(s) + T(s−a,·)] + κ L₄(s−h).
    Matched regularization: h=0, λ=1−ε, κ=εΓη₀⁵.
    Unblended target:       h=a, λ=1,   any fixed κ>0 of dimension m²/time.

The second choice drops the permanent SIA bias. It penalizes changes of slope only. In both cases (3), (4) and proof.md §3.2 give

    (B_a(s)−B_a(r))[z] ≥ κ ‖∇z‖₄⁴/4.
    ((I+Δt B_a)(s)−(I+Δt B_a)(r))[z] ≥ ‖z‖₂²+Δt κ ‖∇z‖₄⁴/4.    (5)

I is the L² mass map. There is no positive lower cutoff on |∇a|, |∇s| or trial thickness. Even at rest with ∇a=0 the increment penalty remains quartic, and the *other* terms are nonnegative without relying on that penalty for a quadratic margin. For a globally level a the old motion vanishes by (2) and the correction at rest is zero. The gradient controls the full norm for differences with zero boundary trace.

**Single-step solvability.** For Δt>0 and source ℓ∈X′, set F=I+Δt B_a−ℓ. Seek s∈K with F(s)[v−s]≥0 for every v∈K. Here K is closed convex and F is continuous and bounded on bounded sets. For clarity, take nested convex hulls of a and the first n members of a countable dense set in K. In their finite-dimensional affine spans projection of x−F(x) onto the hull has a fixed point by Brouwer, identifying the restricted dual by a Euclidean inner product. These VI solutions s_n stay bounded by testing with a and using (5) against F(a). Extract a weak limit s∈K. Monotonicity gives F(v)[v−s_n]≥0 for v in each earlier hull, hence F(v)[v−s]≥0 on K by density. Set v=s+θ(r−s) and let θ decrease to zero to get the VI. Equation (5) gives uniqueness. For the same anchor and L² data, testing two solutions against each other even gives ‖s₁−s₂‖₂≤‖ℓ₁−ℓ₂‖₂. Changing the old surface changes the operator, so this is **not** a time-marching contraction. A new solution in K need not have a Lipschitz ice domain for the next step.

**Small-step variant.** For bounded d one may keep the whole cut-off transport −∫_B W w·∇v without either projection or R when Δt λ‖c‖∞<1. Its cost in (5) is at most Δt λ‖c‖∞‖z‖₂². Only the mass coefficient changes in the step estimate. This uses a supremum including the cutoff, not an average. No such argument controls the missing moving-geometry term in (1).

## 3. Consistency, balance and cost

* At s=a, (1) and matched B_a reproduce Φ^ε(a) exactly. Unblended B_a reproduces Φ(a). This also preserves the respective steady VI when the anchor equals the solution. For a smooth path with ‖s−a‖_X=O(Δt), fixed or uniformly bounded patch constants and uniformly bounded bulk continuity constants, T, R and the change of M_a are O(Δt) in X′. The shifted L₄ increment is O(Δt³) there, versus O(Δt) change for L₄(s) on bounded sets. Thus B_a agrees to O(Δt) in the rate with the target at the old time. Comparing to the new time also needs regularity of the true rate along the path. Formula (1) differs from its new-time target by O(Δt) directly. There is no convergence proof through margin changes. If used for inner iterations with a reset to the current iterate and the physical source held fixed, a genuine fixed point solves the target step. Convergence of those iterations is open.
* All displayed flux operators annihilate the test 1. For (2) the flux is supported on old columns. The projected correction has no exchange across ∂B. With a no-flux equality and constant tests this leaves only the prescribed mass source. In Bueler's K the trace is fixed at b and a global constant increment is inadmissible. Contact can supply a reaction and diffusion can have a boundary flux. **No exact total mass balance for that obstacle step follows.** The old Stokes flux does not transport through a newly wet region in the lagged step. Conversely the old column can carry flux where s=b<a, so a newly dry region may still contribute to the obstacle reaction. Constant-thickness SIA can act on a sloping bare bed even where there is no ice. The increment version suppresses that bias on unchanged ground but still couples neighboring increments across the margin. Motion, positivity outside K and separate conservation on each evolving component are not guaranteed.
* R needs the old divergence, integration on B and a few scalar reductions. The direct version retains every moving-mesh solve. The lagged version fixes the bulk mesh but still requires coupled nonlinear bulk and surface solves, or repeated applications of (2). Transport cutoff and means are extra work compared with ordinary stiffness assembly. An L² rate cap on R does not bound advection, the quartic stiffness or iteration counts. A constant linear diffusion δ adds δk² to a Fourier rate, giving explicit Euler's isolated-mode limit Δt≤2/(δk²). An isolated positive self-adjoint R has the sufficient limit 2/(λβ‖c‖∞) when nonzero. These comparisons say nothing about explicit stability of the coupled system. Implicit solvability in (5) places no similar restriction on Δt. At fixed positive κ the shifted term gives existence even when the bulk is empty. Setting κ=0 loses this W¹˒⁴ argument. There is no cost or accuracy benchmark here.

## 4. Stress tests and matched scales

**Non-independent self-review.** On B=(−1,1), W=x³−x, y=(1−x²)(1−5x²), avg y=0. The unsubtracted transport pairing on y is −256/3465. The signed local fix −dy/2 leaks 16/35 on test 1, and clipping the coefficient still leaks. For w=1+y/10, transport of w plus R(w,w) gives −0.090083, versus +0.001346 in (4). Extend w from the patch into a wet collar with a cutoff and scale it down if necessary for admissibility. This is a counterexample to a transport identity, not a Stokes solution. It also shows why projecting the correction alone in (1) cannot be justified by the proof of (4).

Use the [section study receipt](section.json) and definitions in physical.md, ref 8, unchanged ε=0.01, η₀=500 m. For the short 4.5 m packet the integral of o is zero on any patch containing the packet, since cos⁴(πx/36) contains only modes 0,1,2 on 36 m and the carrier is mode 8. For the 18 m packet it is 9/4 m, so the simple argument below does not apply. For the short packet take W equal to the base trace on the support and taper outside. Then λ R(o,o)/I ≥ −0.495 C by c≥−d/2. No clipping integral needs to be guessed. For β=1 this gives a **lower bound expression** D−0.495 C for (1). The inequality is analytic with exact inputs. Values using stored quadrature for D,C are illustrative substitutions only. The matched old-geometry bound for any packet is the SIA contribution alone, since (3) and (4) add a nonnegative amount. It is not an estimate of the omitted terms.

Rates in yr⁻¹. Tiny and cm are 10 µm and 1 cm amplitudes at 4.5 m. Long denotes 10 µm at 18 m. All additions are to the same matched model, with δ in m²/yr rounded from the diffusion estimate’s single-packet cancellation. The last column substitutes the stored SIA term in the analytic bound for the changed solve.

| H m, local slope, packet | original D | with δ=0.002716 | direct lower expression | matched lagged lower expression |
|---|---:|---:|---:|---:|
| 180, 0, tiny | −0.002025 | 0.003317 | 0.004470 | 0.001836 |
| 210, 0, tiny | −0.005342 | 0.00000075 | 0.005824 | 0.001836 |
| 210, 0.001, tiny | 52.47067 | 52.47601 | 52.48184 | 52.47785 |
| 210, 0, cm | 1835.87865 | 1835.88399 | 1835.88982 | 1835.88582 |
| 210, 0, long | 0.010748 | 0.011121 | — | 0.00000791 |

At 210 m flat, tiny, the original mass-plus-rate pairing changes sign at about 187.2 years for this one numerical pair. The transport scale 0.011165/yr is a weighted mean magnitude, insufficient for a safe step bound. The diffusion cancellation value 0.00271562 is specific to this packet. the diffusion estimate’s sufficient coefficient of about 1.98·10¹⁹ applies conditionally to a different raised-cosine example at this scale. the section study’s transverse contact has slope magnitude 0.15645 and violates the diffusion estimate’s small-height hypothesis for every k. Its exact section has Lipschitz corners with a no-slip bed as required for (2). Sampled strain gives no continuum bound. No new solves, empirical rankings or qualification. The section study retains CONDITIONAL_INDEPENDENT_CHANNELS. Priority, human review, actual time accuracy, costs and whether many-step evolution improves are open.
