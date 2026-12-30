# A counterexample and a restricted diffusion repair

Analytic argument, 30 December 2026. The proofs below are analytic. None of the finite-element output is used. See outside_check.md for the independent review and its limits.

## 0. Target and notation

Use [Bueler v4](https://arxiv.org/pdf/2408.06470v4), (1.5), (2.3), (3.2), (3.14), (4.4), (4.6)–(4.8), Conjectures 3.2 and 4.2. The map has dimension d=2. The same argument works for a d=1 section. Write 3 for the vertical coordinate even in a section, D for the symmetric gradient, p=4/3, μ₀>0 and g₀=ρg>0. Put

S(E)=2ν(E)E,   ν(E)=ν_p(|E|²+μ₀)^{(p−2)/2},   η=ν(0).

For b∈C¹ on the closed map, K consists of W¹˒⁴ surfaces s≥b equal to b on the boundary. In Λ={b<z<s}, u=(U,u₃) is divergence free, zero on the bed and satisfies

(0.1) ∫_Λ [S(Du):Dφ + g₀φ₃]=0

for every solenoidal W¹˒ᵖ field φ zero on the bed (space V). In the mixed equation for general tests subtract π div φ in the integrand. The top traction is zero. Use zero velocity on bare ground. With n_s=(−∇s,1),

Φ(s)[ω]=−∫ u|_s·n_s ω=−∫ q(s)·∇ω,   q(s)=∫_b^s U dz,

by integrating div(ωu). Also Φ^SIA(s)[ω]=Γη₀⁵∫|∇s|²∇s·∇ω, Γ,η₀>0, and Φ^ε=(1−ε)Φ+εΦ^SIA. Conjecture 4.2 assumes 3.2 at r=4 and asks for ε∈(0,1), η₀,α>0 making every difference pairing at least α times the fourth power of the W¹˒⁴ distance. We need no assertion about the truth of 3.2.

**A.** Take a bounded Lipschitz ice domain on a horizontal bed with top of Lipschitz constant ≤10⁻⁶ after zero extension of thickness. Suppose

- (H1) Du is bounded,
- (H2) on a patch P of positive thickness s=h is constant and locally up to that patch u∈W²˒⁴, π∈W¹˒⁴,
- (H3) div_h U(x₀,h)<0 at some x₀∈P.

Then for every ε∈(0,1), η₀>0 some ω∈C_c^∞(P) gives a negative Φ^ε pairing between s+tω and s for all sufficiently small t>0. The same holds for the difference pairing after adding the identity mass term to Δt Φ^ε if Δt>2/((1−ε)|div_h U(x₀,h)|). This is a sufficient condition only.

**B.** Such ice can be placed inside any open ball of constant bed. Thus even monotonicity fails in (4.8) on any bed containing such a ball. The perturbation is confined to that same ball. Neither existence nor uniqueness of the implicit step is decided.

**C.** Section 3 gives an explicit sufficient diffusion on a restricted class, with different ice footprints permitted. Sections 4–5 link the stronger estimate and the distinct modified operators. See [analysis.md](analysis.md) for the derivative, edge hypotheses, reconstruction correction and pressure lift.

### Tools for graph domains

Here are details to avoid importing unverified regularity or uniform domain estimates. Work above a flat bed z=0 with thickness H extended by zero, Lip H≤10⁻⁶. For tests use the space of fields whose extension by zero below the bed is Sobolev on {z<H}. On Lipschitz ice domains with no slip this follows by integration by parts across the bed, since every compact subset of the subgraph misses the contact edge. Vertical integration gives ‖v/H‖_q≤‖∂_zv‖_q on the ice for every q≥1 (ratios only on H>0), and ‖v|_H‖₂≤√(sup H)‖∂_zv‖₂. The inequalities also work in a full infinite slab. We use these two bounds:

(K) ‖∇v‖₂≤32‖Dv‖₂,   ‖∇v‖_q≤10⁶‖Dv‖_q for q=4/3,8.

(B) div has a right inverse with gradient norm ≤2 on L² and ≤10⁶ on L^{8/7}, with zero bed and no top constraint.

For completeness, a whole-space Riesz transform (multiplier −iξ_j/|ξ|) in dimension ≤3 has scalar norm ≤14 for q=8,8/7,4,4/3. Indeed the line Hilbert transform T has norm 1 at 2. The identity (Tf)²=f²+2T(f Tf) follows by squaring f+iTf, whose frequencies are nonnegative, for real smooth rapidly decreasing f. Hence N_{2q}≤N_q+√(1+N_q²) by Hölder, giving N₈<6, then use duality. The integrals are finite first for smooth data by decay, and approximation extends the bounds. Average the directional transforms against the jth component of a uniform sphere direction. Rotation gives the Riesz multiplier times the mean absolute first component, ≥1/2.

On a flat lower half-space extend across its top by adding two reflected copies at depths z and 2z for height z>0. Give the tangential components coefficients 3,−2 and the normal component −3,4. Traces match. In each copy the normal coefficient equals minus depth factor times tangential coefficient, so the symmetric gradient of the extension has norm ≤(1+3+8)‖Dv‖_q. In full space, Δv_i=2∂_j(Dv)_{ij}−∂_i tr Dv (sum over j). Recover ∇v by second Riesz transforms, with norm ≤81·14² from the sum of the component bounds, or ≤√3 at q=2 on arbitrary symmetric inputs, including the shear error. Rotate the frequency to e₁. The nonzero column is 2Ee₁−tr(E)e₁, whose first component squared costs at most three times the sum of diagonal squares and whose other entries cost twice the off-diagonal Frobenius square. Thus 12√3(1+δ)/(1−12√3δ)<32 for δ=Lip H≤10⁻⁶. These identities give a linear reconstruction from symmetric gradients, first on smooth fields and then by convolution and cutoff. Flatten the graph by z=y+H(x). The flat symmetric gradient equals the physical one composed with this map plus a linear error of norm ≤Lip H times the flat full gradient (vertical derivative unchanged). The flat reconstruction composed with this error has norm at most 12·81·14²·10⁻⁶<1/4. Summing the geometric series and undoing the shear gives (K). If only ∇v∈L^{4/3} and Dv∈L² or L⁸ are known, the series agrees in the two spaces by convergence in distributions. This also proves the upgrade used below.

For (B), extend f by zero outside the ice and solve (∂_z+|D_x|)w=f forward from below, i.e. convolve in depth with 1_{t>0} exp(−t|ξ|) at horizontal frequency ξ. Use v=(R_x w,w) with R_x the vector of horizontal Riesz transforms. Then div v=f and v vanishes below the bed. In joint Fourier variables the multiplier of ∂_j w is iξ_j(|ξ_h|−iξ₃)/|ξ|² with ξ now the full frequency. This is a sum of one double Riesz product and at most two double products followed by a horizontal Riesz transform (expand |ξ_h|). Thus the gradient bound is ≤9·14·14²(1+2·14)<10⁶, and at 2 it is ≤√2 by the squared multiplier sum. Approximate by smooth forces supported above the bed and use vertical integration on bounded height intervals. Restrict to the ice. This proves (B), including for disconnected support.

On bounded Lipschitz ice domains here (0.1) has a unique velocity. Minimize the integral of (2ν_p/p)(|Dv|²+μ₀)^{p/2}+g₀v₃ on V. The bounds above give coercivity, a bounded minimizing sequence has a weakly convergent subsequence in the closed space, and convex tangent inequalities give weak lower semicontinuity. Strict convexity and (K) give uniqueness. The identical argument for quadratic energy works in the slab with bounded linear loading. The same lift (B) works at 4/3 with the displayed Riesz bound. For bounded caps apply the residual of (0.1) to Bf for f∈L^{4/3}. It is bounded by stress growth and vertical integration. Duality gives π∈L⁴ with no mean constraint since the residual vanishes on v−B div v. For H¹ solutions with square-integrable stress and loading bounded in gradient norm, apply the residual to (B) to represent it by a unique L² pressure, since it vanishes on solenoidal tests.

We use the elementary continuity estimate for W¹˒⁴ in m=d+1≤3 up to the smooth faces and transverse edges below. In local flattened coordinates reflect across the coordinate faces. On a ball of radius r, integrating along rays from a point in its inner half bounds the difference from the ball average by C∫|∇f(y)| |x−y|^{1−m}dy ≤ C r^{1−m/4}‖∇f‖₄ by Hölder. Compare two points in the same ball and pass from mollifications. This gives the stated Hölder control also for first derivatives of W²˒⁴ fields.

## 1. Proof of Theorem A

Write ρg=g₀. Constants C may depend on the base glacier and a fixed patch neighbourhood. In §1.5 they are independent of the cutoff a, radius ρ₀ and frequency k unless marked C_a. Take t positive.

### 1.1 Transport to a fixed domain
Let ω ∈ C_c^∞(P), χ a smooth cut-off with χ = 1 near z = h and support so close to h that V := ω(x)χ(z)e₃ vanishes near the bed. T_t(x,z) = (x, z+tωχ) maps Λ onto Λ_t := Λ(b,s+tω) for small |t| and is the identity outside a set N = {x ∈ supp ω, h−δ<z<h}. Put P_tφ = ((DT_t φ)/det DT_t)∘T_t^{−1}. P_t is a bijection V(Λ) → V(Λ_t) (change variables in the integral against any scalar test gradient, using the chain rule), and since T_t preserves x, (P_tφ)·n_{s+tω}(x) = φ·n_s(x) on the surfaces by multiplying the last row and subtracting the graph slope times the horizontal rows. Write u_t for the Stokes velocity on Λ_t and û_t = P_t^{−1}u_t. As n_s = e₃ on P,

(1.1) (Φ(s+tω)−Φ(s))[ω] = −∫_P (û_t−u)₃ ω dx. (exact)

### 1.2 ‖û_t − u‖_{W^{1,p}} ≤ Ct
Let d = û_t−u, R_t(φ) = ∫_{Λ_t} S(DP_tu):DP_tφ + ρg(P_tφ)₃. By (0.1) R₀ = 0. Pulled back to Λ, the integrand of R_t differs from that of R₀ only in N, where u and ∇u are bounded, so |R_t(φ)| ≤ Ct‖φ‖_{W^{1,1}(N)}. Subtracting from the equation of u_t,

(1.2) ∫_{Λ_t} [S(DP_tu + DP_td) − S(DP_tu)]:DP_tφ = −R_t(φ), φ ∈ V(Λ).

DP_tu is bounded uniformly in t (H1, H2). Integrating DS along the segment and using its least eigenvalue ≥2(p−1)ν gives, for |A| ≤ M, (S(A+B)−S(A)):B ≥ c min(|B|²,|B|^p). With φ = d, y := |DP_td|∘T_t and I := ∫_Λ min(y²,y^p): I ≤ Ct‖d‖_{W^{1,p}} ≤ Ct‖y‖_p, using (K) on Λ (DP_td∘T_t = Dd + O(t)(|d|+|∇d|)). Since ‖y‖_p ≤ C(I^{1/2}+I^{1/p}), I ≤ Ct(I^{1/2}+I^{1/p}); if I > 1 this gives I^{1−1/p} ≤ 2Ct, impossible for small t; so I ≤ 1 and I ≤ Ct². Hence ‖y‖_p ≤ Ct, which is the claim. Also |{y>1}| ≤ I ≤ Ct².

### 1.3 The derivative
w_t = d/t is bounded in W^{1,p}; along a sequence t→0, w_t ⇀ ŵ in W^{1,p}, so the integral against ω of the top trace converges by vertical integration and (1.1) gives

(1.3) t^{−2}(Φ(s+tω)−Φ(s))[tω] → −∫_P ŵ₃ω dx.

On E_t = {y ≤ 1}, ∫_{E_t}(y/t)² ≤ C, and ∫_{E_t^c} y/t ≤ C|E_t^c|^{1/p'} → 0, so Dŵ is the weak L² limit of 1_{E_t}(DP_tw_t)∘T_t; in particular ŵ ∈ H¹ by (K). Let φ ∈ V∩H¹ and divide (1.2) by t. On E_t the left integrand is [∫₀¹DS(DP_tu+θDP_td)dθ] (DP_tw_t):DP_tφ with bounded continuous DS and y → 0 in L^p, so (dominated convergence for the coefficient times DP_tφ, strong in L²) it tends to
a(ŵ,φ) := ∫_Λ DS(Du)[Dŵ]:Dφ.
On E_t^c, |S(A+B)−S(A)| ≤ C|B|^{p−1}, so that part is at most
(C/t)(∫y^p 1_{E_t^c})^{1/p'}‖1_{E_t^c}|DP_tφ|‖_p ≤ C t^{2/p'−1} |E_t^c|^{1/p−1/2} o(1) ≤ C t^{2/p'−1+2/p−1}o(1) = o(1).
Therefore a(ŵ,φ) = −G(φ), G(φ) := lim R_t(φ)/t, a continuous functional on H¹ depending only on φ|_N.
Here DS(E)[F] = 2ν(E)(F − (2−p)(E:F)E/(|E|²+μ₀)); a is symmetric, bounded on H¹ and a(v,v) ≥ c‖Dv‖²_{L²} ≥ c'‖v‖²_{H¹} because Du is bounded and μ₀ > 0. So ŵ is unique and (1.3) holds for t → 0.

### 1.4 Computing G
Let B(v) = (V·∇)v − (v·∇)V + (div V)v. Then d/dt|₀P_tv = −B(v), B(v) is supported in N, and div B(v) = 0 if div v = 0. For φ smooth near the closure of N, div φ = 0, differentiate R_t(φ) (moving boundary: velocity ω at z=h):
G(φ) = −a(B(u),φ) − [∫S(Du):DB(φ)+ρgB(φ)₃] + ∫_P ω(S(Du):Dφ+ρgφ₃)dx.
This calculation needs only H2. For smooth φ on N use the chain and product rules in the pulled-back integral, grouping transport as div(V times the original integrand). The weak derivatives of Du are in L⁴ there. The bracket is zero by (0.1), since B(φ) is supported there and solenoidal. On P the full stress σ = S(Du)−πI has σe₃ = 0 (natural condition, valid pointwise by H2), and S(Du):Dφ = σ:∇φ = Σ:∇_hφ_h, Σ := horizontal block of σ. Thus

(1.4) G(φ) = −a(B(u),φ) + ℓ(φ), ℓ(φ) := ∫_P [−div_h(ωΣ)·φ_h + ρgωφ₃]dx.

Here −div_h is distributional on the patch. For a compactly supported lifting F of a scalar entry of ωΣ into the patch collar,
∫_{top} F ∂_i φ_j = ∫_N (∂_z F ∂_i φ_j − ∂_i F ∂_z φ_j)
by integrating in z then x_i. Take a collar slightly larger than the support. Thus the expression is H¹-continuous. Any φ ∈ V∩H¹ is an H¹(N) limit of fields smooth and divergence-free near the closure of N (shift down, mollify); the computation for those approximants is local (use the derivative of R_t−R₀), so (1.4) holds for it. With u' := ŵ − B(u) ∈ V∩H¹,

(1.5) a(u',φ) = −ℓ(φ) for all φ ∈ V∩H¹.

On P, div V = 0, so B(u)₃ = ω∂_zu₃ − U·∇ω = −ω div_hU − U·∇ω and −∫B(u)₃ω = ∫ω²div_hU + ½∫U·∇(ω²) = ½∫ω²div_hU. So (1.3) becomes

(1.6) t^{−2}(Φ(s+tω)−Φ(s))[tω] → Q(ω) := ½∫_P ω² div_hU dx − ∫_P u'₃ω dx.

### 1.5 The second term of Q is small for short ripples
Let D₀ = Du(x₀,h). As σe₃ = 0 on P, D₀ has no (i,3) entries, i horizontal. Let e = e₁ be a horizontal unit eigenvector of D₀ (and e₂ the other if d = 2), with eigenvalues d₁,(d₂),d₃. Take nonzero a and ω = a(x)cos(k e·x), a ∈ C_c^∞ supported in the ball of radius ρ₀ about x₀, with ρ₀ below a fixed bound. ‖a‖ is the L² norm.

*Bound on u'.* Put φ = u' in (1.5). Lift ωΣ by multiplying ω by the actual horizontal stress block below the top and κ(z)exp(k(z−h)), with κ smooth, one near h and supported in the collar. Its gradient norm in L² is ≤C√k‖a‖+C_a, by bounded stress, its L² first derivatives and vertical integration of exp(2k(z−h)). Use the preceding identity, the vertical trace bound for gravity and ellipticity to get

(1.7) limsup_{k→∞} k^{−1/2}‖u'‖_{H¹} ≤ C‖a‖.

*An explicit field.* Let A₀ = DS(D₀), η₂ = ν(D₀), r = 1 − (2−p)(d₁−d₃)²/(2(|D₀|²+μ₀)). As (d₁−d₃)² ≤ 2|D₀|², p−1 ≤ r ≤ 1. Let c = √r, q = √(1−r) and
G(y) = −(1/(2cη₂)) e^{cy}(cos qy − (c/q) sin qy), y ≤ 0 (for r = 1: −(1/(2η₂))(1−y)e^y).
Since G'' = 2cG' − G, one checks: G'''' + (2−4r)G'' + G = 0, G'(0) = 0, G''(0)+G(0) = 0, G'''(0) = 1/η₂. Let κ(z) be a cut-off equal to 1 near h and 0 near the bed,
ψ = k^{−2}a(x)κ(z)G(k(z−h)) sin(k e·x), v = (∂_zψ)e₁ − (∂₁ψ)e₃.
v is divergence-free, vanishes near the bed, so v ∈ V∩H¹. On P: v_h = k^{−1}aG'(0) sin = 0 and v₃ = O(k^{−1}). So by its first form
(1.8) |ℓ(v)| = |∫_P ω(Σ:∇_hv_h + ρgv₃)| ≤ C_a k^{−1}.

*Its equation.* In decay estimates below use c/2 in place of c in exponential bounds to absorb the polynomial at r=1. Up to terms bounded by C_a k^{−1}e^{ck(z−h)}, Dv has entries (11) = −(33) = α := aG'cos, (13) = γ := ½a(G''+G) sin (argument k(z−h), phase k e·x). Then A₀[E] has (13) entry 2η₂γ, (11)−(33) = 4η₂rα, no other off-diagonal entry, and (22) entry a multiple of α. Let Π = A₀[E] − ϖI, ϖ chosen so that
Π₃₃ = aη₂[G'''+(1−4r)G']cos, hence Π₁₁ = aη₂[G'''+G']cos, Π₁₃ = aη₂[G''+G]sin.
In div Π the terms of order k are: e₁: kaη₂[−(G'''+G')+(G'''+G')]sin = 0; e₃: kaη₂[G''+G+G''''+(1−4r)G'']cos = 0. The rest contains ∇a and is ≤ C_a e^{ck(z−h)}. On P, Πe₃ = ωe₃ exactly by the values of G at 0. For φ ∈ V∩H¹, ∫A₀[E]:Dφ = ∫Π:∇φ = ∫_Pωφ₃ − ∫div Π·φ. As on the supporting columns ∫e^{ck(z−h)}|φ|² ≤ Ck^{−1}‖φ‖²_{H¹}, the last term is ≤ C_a k^{−1}‖φ‖_{H¹}; the neglected part of Dv contributes ≤ C_a k^{−3/2}‖φ‖_{H¹}. Finally |DS(Du)−A₀| ≤ C(ρ₀^{1/4}+|z−h|^{1/4}) on supp v by H2 and ‖Dv‖_{L²} ≤ C‖a‖k^{−1/2}+C_ak^{−3/2}. Altogether

(1.9) |a(v,φ) − ∫_Pωφ₃| ≤ [Cρ₀^{1/4}‖a‖k^{−1/2} + C_a k^{−3/4}]‖φ‖_{H¹}.

*Conclusion.* Put φ = u' in (1.9) and use a(v,u') = a(u',v) = −ℓ(v), (1.7), (1.8): limsup_k |∫_P ωu'₃| ≤ C₂ρ₀^{1/4}‖a‖², C₂ independent of a and ρ₀. Since ω² ⇀ a²/2 (integrate the doubled frequency against smooth approximations by parts),

(1.10) limsup_{k→∞} Q(ω) ≤ ¼∫a² div_hU dx + C₂ρ₀^{1/4}‖a‖².

By (H3) div_hU ≤ −m < 0 near x₀. Choose ρ₀ with C₂ρ₀^{1/4} < m/8, then k large: Q(ω) < 0.

### 1.6 The added term is quartic
∇s = 0 on P ⊃ supp ω, so (Φ^SIA(s+tω)−Φ^SIA(s))[tω] = Γη₀⁵t⁴∫|∇ω|⁴. With (1.6),
(Φ^ε(s+tω)−Φ^ε(s))[tω] = t²[(1−ε)Q(ω) + o(1)] + εt⁴Γη₀⁵∫|∇ω|⁴ < 0 for small t > 0. s+tω ≥ b for small t and boundary values are unchanged. ∎

*Corollary 2.* The pairing for F is t²[∫ω² + Δt(1−ε)Q(ω)] + o(t²), and by (1.10), ∫ω² → ½‖a‖² and continuity of div_hU, Q(ω)/∫ω² can be brought arbitrarily close to (or below) ½div_hU(x₀,h). ∎

## 2. Proof of Theorem B

Translate so that b = 0 on |x| < R. Let η = ν_pμ₀^{(p−2)/2}. "Linear Stokes" means S(E) = 2ηE. For div-free φ vanishing on z = 0, ∫_Λφ₃ = ∫div((z−1)φ) = ∫(s−1)φ·n_s dx, so gravity acts as the surface load −ρg(s−1).

**2.1 Flat slab.** In {0<z<1} (d-dimensional map) with load −ρgφ(x)e₃ and linear Stokes, take one Fourier mode, k = |ξ|. The stream function A z sinh kz + B(sinh kz − kz cosh kz) meets no-slip; zero tangential traction at z=1 gives B = A(cosh k + k sinh k)/(k² cosh k); for a cosine load the velocity components along ξ and vertically are ψ′ sin and −kψ cos. Substitution gives (∂²_z−k²)²ψ=0 and η(ψ‴−3k²ψ′)/k=−ρg φ̂ at 1, hence
Fourier transform of div_hU|_{z=1} = T(|ξ|)φ̂, T(k) = (ρg/2η) k²/(cosh²k + k²).
T is a smooth function of |ξ|², exponentially decaying with all derivatives, T(0) = 0, T ≢ 0. So its kernel K is real, smooth, not identically zero, and ∫K = T(0) = 0. Hence K < 0 on a non-empty open set; fix x₀ ≠ 0 there. Take a smooth φ ≥ 0, ∫φ = 1, supported so near 0 that x₀ ∉ supp φ and (K*φ)(x₀) < 0.

**2.2 Perturbed infinite slab.** Give the top height 1+ζφ and impose just the load −g₀ζφ n_s per map area. Use the Piola map of §1.1 to the flat slab. This fixes the solenoidal space and transforms the right side exactly into ζ times the flat load. The quadratic form changes by O(ζ) in H¹ operator norm by the product rule (φ fixed). By (K) and vertical integration it stays coercive. Testing first with the pulled velocity and then subtracting ζ times the flat response and testing with the difference gives O(ζ) velocity and O(ζ²) error in H¹. Choose a nonzero nonnegative smooth test β compactly supported where K*φ<0 away from the bump. Thus −∫∇β·U_ζ|_1<0 for small fixed ζ>0 by the trace bound. Make the bump slope ≤10⁻⁷.

**2.3 Finite glacier.** Keep this height for |x|≤L and taper radially to zero in a fixed width M₀ outside L, with smooth join, slope ≤5·10⁻⁷ and terminal angle θ>0 with tan θ=10⁻⁷. For instance integrate a smooth ramp from 0 to tan θ constant near its ends, rescaling the interval to give unit drop. Set height zero beyond. Take L arbitrarily large compared with this fixed width. For the linear solution use the equivalent surface loading above, including the taper (pressure shifted by a hydrostatic term). Its functional norm is ≤C(1+L)^{(d−1)/2} by vertical integration and the area of the taper. Hence the squared H¹ velocity and L² shifted pressure norms are O((1+L)^{d−1}) by (K),(B).

The difference (w,P) from the infinite bumped solution satisfies the homogeneous mixed equation in the common core with zero traction difference. On the infinite bumped layer let χ be one inside radius j, zero outside j+1≤L and |∇χ|≤2. Extend (χw,χP) by zero. Testing the difference with χ times an arbitrary field gives a mixed residual bounded in gradient dual norm by C times the H¹×L² norm on the intervening shell, since the only extra terms contain ∇χ. The divergence defect ∇χ·w has the same L² bound. These two bounds control the global H¹×L² norm of the cutoff pair: subtract (B) applied to the defect, test with the resulting solenoidal field using (K), then recover pressure with (B). Thus if E(j) is the squared norm inside radius j, E(j)≤C(E(j+1)−E(j)) uniformly. Iteration gives E(j)→0 at fixed j as L→∞ since exponential decay beats the polynomial energy bound. Fix finite L giving −∫∇β·U_L|_1<0. We used only averaged traces.

**2.4 Linear regularity on this fixed domain.** Use [Maz’ya and Rossmann, math-ph/0412073](https://arxiv.org/pdf/math-ph/0412073), §§2.2, 5.1–5.4, specifically (5.3), Theorems 5.1 and 5.3. For the actual implication use their [later explicit global statement](https://arxiv.org/pdf/math-ph/0602054), (1.7), (1.9)–(1.10), (3.1) and Theorem 3.2(i)–(iv), which avoids the earlier Theorem 5.3’s cross-reference to local cone equations (5.11)–(5.12). We need the solution map from volume force L⁴ to W²˒⁴ velocity and W¹˒⁴ pressure with homogeneous boundary data. Return to the original body force. Divide pressure and force by η. The faces are type 0 (no slip) and 3 (full traction). In three dimensions they are smooth with a closed smooth transverse edge and no vertices. Local face defining functions together with the edge coordinate straighten the pair. Thus the vertex strip condition is empty and zero weights in W mean ordinary Sobolev norms. The bed eliminates rigid motions, and pressure is fixed by the free face.

Here is a direct check of the **entire** edge gap. In the dihedral pencil put velocity proportional to r^λ, pressure to r^{λ−1}, independent of the axial variable. The axial mode has Dirichlet and Neumann ends, first positive exponent π/(2θ). In the plane write a,b for radial and angular velocity amplitudes and c,d for shear and angular normal stress amplitudes (viscosity one). The radial normal amplitude is d+4λa by incompressibility. Divergence and equilibrium in polar coordinates give, with prime denoting angle derivative,

a′=c−(λ−1)b,   b′=−(λ+1)a,   c′=−4λ²a−(λ−1)d,   d′=−(λ+1)c.

Starting at a=b=0, the map from initial (c,d) to terminal (c,d), writing C=cos(λθ), S=sin(λθ), is

    [ C cos θ − λS sin θ     −(λ−1)C sin θ ]
    [ −(λ+1)C sin θ          C cos θ + λS sin θ ].

Indeed each entry solves (∂²+(λ+1)²)(∂²+(λ−1)²)f=0 by the characteristic polynomial of the system and matches its first four initial data. The determinant is C²−λ²sin²θ, including λ=0,1. For 0≤Re λ≤3/2 and 0<θ≤π/8, cos(λθ)=±λ sin θ is impossible: the minus sign contradicts the real part, the plus sign forces Im λ=0 by the imaginary part, and cos(3θ/2)>3 sin θ/2 (already at π/8 by cos x≥1−x²/2 and sin x≤x). The same strict gap extends slightly beyond 3/2. This derivation avoids assuming that the list of eigenvalues in §2.2 is exhaustive.

In (5.3) the sum of face types is odd, so μ is the first positive real part. The later Theorem 3.2 with s=4, β=δ=0 requires max(2−μ,0)<2/s<2, just checked. The compatibility lift is zero for zero divergence and homogeneous data, in the unweighted W spaces. The force in the volume is L⁴, defining a weak functional by vertical integration. This gives the claimed regularity from the weak solution. The estimate follows by closed graph (convergence in the target passes the weak equation, whose solution is unique).

For a plane section first solve weakly by §0. Rotate around a vertical axis outside the section so radius R stays bounded away from zero. Take radial and vertical components (a,w) equal to the plane velocities, no swirl and the same pressure. In the revolved domain the new divergence is a/R. The extra terms in −Δu are −∂_R(a,w)/R+(a/R²,0) in those components. The new top traction is unchanged since its normal has no swirl component. These equations hold weakly too, by angular averaging tests and using R times the averaged components in the plane equation. In the stress form include also −∇(a/R) in the body force, so the Laplacian form (5.1) has just the displayed extra terms. In particular, in the weak formulation with nonzero divergence use the corresponding divergence correction when converting (5.1) to symmetric stress. All these volume terms are L². Use the later Theorem 3.2 at s=2 and then 4 with g=−a/R. For both, the correction in (1.7) is +∇g, and g is in V¹˒ˢ whenever a∈W¹˒ˢ with zero bed trace. In straightened polar coordinates the extra integral is of |a/r|^s, controlled by integrating ∂_angle a from the bed and using |∂_angle a|≤Cr|∇a|. This supplies the zero lift. To see the upgrade after s=2, the plane first derivatives are W¹˒² by restriction in product coordinates. They are L⁴: reflect in local charts and apply ∫|f|⁴≤4‖f‖₂²‖∂₁f‖₂‖∂₂f‖₂ to compactly supported pieces, by integrating ∂_i(f²) in each direction and multiplying. Thus the second application is justified. Restrict back and use closed graph as above.

**2.5 Small copy.** On the fixed geometry write S_λ(E)=S(λE)/λ, h=ν(λDv)/η, τ=2ηDv−PI and physical scaled pressure hP. For f=−g₀e₃, −div(hτ)=f and zero traction are equivalent to

−div τ=f/h+τ∇log h,   τn=0.

Use this right side evaluated at the preceding iterate in the linear inverse of §2.4. On a fixed unit ball about the linear pair in W²˒⁴×W¹˒⁴ the change from f and its Lipschitz constant in L⁴ are O(λ²). Indeed h=(1+λ²|Dv|²/μ₀)^{(p−2)/2}, ∇log h=(p−2)λ² Dv:∇Dv/(μ₀+λ²|Dv|²), and Dv and P are uniformly bounded by §0. Subtraction uses the same bounds and the product rule. For small λ the iteration stays in the ball and successive differences decrease geometrically, giving a solution converging to the linear pair. The averaged sign persists, so continuity gives a point of strict convergence on the flat patch. Integration by parts gives (0.1) also for W¹˒ᵖ tests (bounded continuous stress, divergence in L⁴, use local reflection and approximation).

Scale all lengths by λ and velocities by λ², pressure by λ. This solves the original Glen problem with unchanged gravity, and multiplies strain and surface divergence by λ. Fit the copy strictly inside the constant-bed ball, setting surface equal to bed everywhere else. H1–H3 follow. The base slope and strain can both be made arbitrarily small by choosing the taper and bump first, then λ. ∎

## 3. A sufficient amount of linear diffusion

**Theorem C (restricted repair).** Use a horizontal bed, a map contained in a cube of side L, and any two admissible surfaces with Lipschitz ice domains and no-slip solutions. The empty glacier is allowed. Suppose |Du|≤M in both, and their zero-extended thicknesses have Lipschitz constants ≤s₀. Put

m=(p−1)(1+M²/μ₀)^{(p−2)/2},   hₘ = maximum ice thickness across the pair divided by L,   G=g₀L/(2η).

A common upper bound hₘ≤1 can be used for a class. The zero extension and the slope bound give hₘ≤s₀ by comparison with the side of the cube.

If s₀≤min(10⁻⁶,m/10⁶), then the following diffusion coefficient suffices:

**δ ≥ (1−ε) L² · 10²³ hₘ (M+hₘG)/m.**

Add δ∫∇s·∇ω to Φ^ε(s)[ω]. The resulting difference pairing is at least εΓη₀⁵‖∇(s₁−s₂)‖₄⁴/4. This proves monotonicity and a fourth-power lower bound on this class. There is no lower bound on thickness, common footprint assumption or strain hypothesis on intermediate surfaces. The price is a very small slope ceiling and a large sufficient coefficient. For fixed M and material parameters the ceiling is independent of L, and the sufficient coefficient tends to zero on shrinking maps, or as the thickness ceiling goes to zero at fixed L. The proof does not settle arbitrary slope bounds or give a useful glacier-scale prescription.

**Normalization.** Divide lengths and velocities by L and stress and pressure by 2η. Retain the symbols H,u,π for normalized thickness, velocity and pressure. The forcing has norm G, heights and volumes are ≤hₘ, and strain is unchanged. The normalized stress A=S/(2η) is 1-Lipschitz, and DA≥mI for |E|≤M by §1.3. Extend A outside that ball by extending its radial magnitude linearly with slope m. The radial and tangential eigenvalues stay in [m,1], so the extension is globally m-monotone and 1-Lipschitz, with |A(E)|≤|E|. If hₘ=0 or M=0 the fluxes vanish and we are done. This auxiliary extension changes neither endpoint equation.

Write H=max(H₁,H₂), Λₘ={0<z<H}, w=H₁−H₂, N=‖∇w‖₂ on the map. Each original field obeys

(3.1) ‖∇u_i‖₈+‖u_i/H_i‖₈+‖π_i‖₈ ≤ 4·10⁶ hₘ^{1/8}(M+hₘG).

Indeed (K) upgrades from p, and the pressure estimate follows by testing the mixed equation with (B) on arbitrary L² data f. The stress and load bound the result by 10⁶ hₘ^{1/8}(M+hₘG)‖f‖_{8/7}, giving the assertion by duality. Below, all energy tests on Λₘ use the zero extension convention of §0, so Λₘ itself need not be Lipschitz.

### 3.1 Comparison on a common domain

For either i put a=H−H_i, r=a/H on wet columns. Thus a is a positive part of ±w, Lip a≤2s₀, ‖∇a‖₂≤N. Define χ=1 for r≤1/16, zero for r≥1/8 and linear between. On r<1/8 map a column to its true height by

T(x,z)=(x,z−V),   t=H(x)−z,   V=(1−2t/H)_+ avg_{|y|<1} a(x+ty).

Use the zero extension of a. This keeps the bed fixed and moves the top exactly. Write B_t=avg_{|y|<1}|∇a(x+ty)| and B=r+B_t+∫₀¹ B_{ut}du. The average in V differs from a by at most t∫₀¹ B_{ut}du≤2s₀t by integration along rays. Differentiating at fixed t and in t costs at most B_t each. Consequently |∇V|≤10 B, |∇V|≤1/2 on these columns (the cutoff derivative is ≤(2+4s₀)/H and the averaged value ≤a+s₀H on its support). Thus J=det DT lies in [1/2,3/2], ‖DT^{-1}‖≤2, ‖DT^{-1}−I‖≤20 B in operator norm. Also H|∇χ|≤48s₀ and 1−χ≤16r.

The key estimate is

(3.2) ‖H B‖_{8/3,Λₘ} ≤ 10 hₘ^{3/8} N.

In fact ‖a‖₂≤N by line integration in one map direction across the unit cube. In two map dimensions ‖a‖₄≤2N by the elementary estimate in §2.4, in one by the supremum bound. Thus ‖Hr‖_{8/3}≤2 hₘ^{3/8} N by integrating over the column. For B_t use ‖B_t‖₂≤N by averaging translations and ‖B_t‖_∞≤t^{−d/2}N by Cauchy–Schwarz. Thus ∫B_t^{8/3}dx≤t^{−d/3}N^{8/3}, integrable for 0<t<1. Replacing t by ut costs at most u^{−d/8} in the norm, integrable in u. Both these terms carry the factor H≤hₘ≤hₘ^{3/8}. This smoothing at distance t from the top avoids any pointwise bound on the full velocity gradient.

Set v_i=χ(u_i∘T), P_i=χ(π_i∘T), zero where χ vanishes. With pulled quantities indicated by a tilde set

F_i=hₘG+|∇u_i|̃+|π_i|̃+|u_i/H_i|̃

where only hₘG is retained off the mapped columns. Then ‖F_i‖₈≤10⁷ hₘ^{1/8}(M+hₘG) by (3.1) and J≥1/2. Products are legitimate Sobolev fields for velocity: locally where H>0 this is the chain rule and a cutoff with zero value at the interface. At H=0 use the subgraph convention, with the map the identity near the bed. Alternatively cut off at H<τ with a linear transition to 2τ and let τ decrease to zero. The added gradient is bounded by 2s₀|v_i|/H on the vanishing strip, tending to zero in L². The same cutoff argument applies to tests transferred with χ.

For each endpoint we have the following inequalities with R=10¹⁵ hₘ^{1/2}(M+hₘG)N:

(3.3) ‖H div v_i‖₂ ≤ R,
|∫_{Λₘ} [A(Dv_i):Dψ−P_i div ψ+Gψ₃]| ≤ R ‖∇ψ/H‖₂,
‖q_i−∫₀^H (v_i)_h dz‖₂ ≤ √(hₘ) R.

Here ψ is any bed-zero H¹ test with finite displayed norm. Details of the constants follow. On mapped columns ∇v_i=χ(∇u_i)̃ DT+ũ_i⊗∇χ. The last term is bounded by 48s₀ F_i and is supported on r≥1/16. Thus |∇v_i−(∇u_i)̃|≤100 B F_i and |div v_i|≤200 B F_i. In the original mixed equation take (χψ)∘T^{-1}, extended by zero. Pulled back, the stress term including pressure is

∫ J (A((Du_i)̃)−π̃_i I) : [(χ∇ψ+ψ⊗∇χ) DT^{-1}].

Subtract this and the pulled gravity term ∫JχGψ₃ from the desired equation. Using |J−1|≤10B, 1−χ≤16B, the inverse bounds above, the Lipschitz stress and H|∇χ|≤48s₀·16B bounds the error density by 10⁴ B F_i (|∇ψ|+|ψ|/H). On unmapped columns the only term is gravity, controlled since r≥1/8. Integrate using ‖ψ/H²‖₂≤‖∇ψ/H‖₂ and ‖H B F_i‖₂≤10⁸ hₘ^{1/2}(M+hₘG)N by (3.2). For flux, on mapped columns the difference integrates (J−χ)Ũ_i, bounded in magnitude before integration by 26 H B F_i. Cauchy–Schwarz in a column of height ≤hₘ gives the desired norm bound. On unmapped columns integrate |U_i|≤H |u_i/H_i| vertically in the original domain and use H≤8a there and ‖a‖_{8/3,Λₘ}≤2 hₘ^{3/8} N and the same vertical Cauchy–Schwarz bound. This proves (3.3).

### 3.2 Weighted energy estimate

Put d_v=v₁−v₂, P=P₁−P₂, X=‖H∇d_v‖₂, Y=‖HP‖₂, Z=‖HDd_v‖₂, R₀=2R. The vertical bound gives ‖d_v‖₂≤X. Applying (K) to H d_v gives X≤32 Z+33s₀ X, hence X≤64 Z. For z₀=(B) applied to HP, test the difference with H z₀. We have ‖∇z₀‖₂≤2Y and ‖z₀/H‖₂≤2Y. Expanding div(H z₀) gives

Y² ≤ 2(1+s₀)(X+R₀)Y+2s₀Y²,   hence Y≤4(X+R₀).

Now test with H² d_v. Monotonicity, the product rule, (3.3) and ‖H div d_v‖₂≤R₀ give

m X²/4096 ≤ m Z² ≤ (1+2s₀)R₀X+2s₀ X²+Y(R₀+2s₀X)
≤ 10s₀ X²+7R₀X+4R₀².

As s₀≤m/10⁶, this gives X≤10⁵ R₀/m (split at X=R₀). By (3.3) and vertical integration, ‖q₁−q₂‖₂≤√(hₘ) (R₀+X)≤10²³ hₘ (M+hₘG)N/m. Consequently the adverse pairing is bounded by this coefficient times N². Returning to physical variables multiplies the coefficient by L² because the flux scales as L² and slopes do not change. The proposed diffusion absorbs the whole adverse term with its factor 1−ε. Finally for vectors x,y and h=x−y, c=(x+y)/2,

(|x|²x−|y|²y)·h=|h|⁴/4+|c|²|h|²+2(c·h)².

This gives the stated remaining bound. The fixed zero boundary difference also controls its L⁴ norm by L times its gradient norm by line integration. ∎

**Limit of the §3 test.** For larger slopes the weighted test produces a multiple of s₀X² which this argument cannot absorb. The high-frequency obstruction in A alone cannot exclude a fixed diffusion, since its quadratic cost grows like frequency squared. Conversely for the fixed ω selected in A, every δ below −(1−ε)Q(ω)/∫|∇ω|² still fails on the unrestricted K. No uniform strain estimate for those perturbed solutions is needed or asserted in A.

## 4. Weighted diffusion for larger interior slopes

Keep §3's scaling, flat bed, zero extensions, strain ceiling, mixed equations and notation. Put H=max(H₁,H₂). With 0<k≤hₘ require both Lipschitz constants ≤0.20 and |∇H|≤s≤min(0.05,0.32√m) a.e. on H≤2k. The proof in [diffusion.md](diffusion.md), including the endpoint and changed-column estimates, replaces the §3 weight H² by min(H,k). On the support of its derivative the horizontal and vertical estimates combine to √(1.11²+1/2)<1.32. The pressure term then gives a leading loss ≤(1.32+1.31·1.11)s/√m≤0.887712. The resulting energy bound gives (1) there, with the same quartic remainder as §3.2. No solution along an interpolated path is needed. Neither the strain bound nor the small-height condition follows from sampled interior slopes.

## 5. Two distinct changes to the evolution law

[stabilization.md](stabilization.md) §1 uses the absolute bound before (1.10). With a matched horizontal trace near the compressive point the projected increment correction multiplies the leading term by 1−β. For β≠1 choose the support small, the frequency large and finally the amplitude small. Equality gives no sign. In §2 of that supplement the bulk solve instead stays on the old domain. The stress difference tested against the velocity difference and the projected transport are nonnegative. The quartic penalty and mass then give (5) there and a unique solution for one modified step under its stated hypotheses. A trial surface can fail those hypotheses as the next anchor. Neither result decides solvability for the original moving domain.
