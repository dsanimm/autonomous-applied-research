# Proofs

Sections 1-3: stationary onset. Section 4: window at small viscosity. Sections 5-6: bound on the viscosity ratio.

## 1. Setting

For zero axial wavenumber, incompressibility and the wall conditions force zero radial velocity. The odd term vanishes and the other components decay by viscosity. Below assume k ≠ 0.

Axisymmetric disturbances (u(r), v(r), w(r)) e^{st+ikz} of Taylor-Couette flow, odd-viscosity vector along z, constant density. Equations (S14) of the supplement of arXiv:2309.09594 are, with L = d²/dr² + (1/r)d/dr − 1/r² − k²,

    k^-2 (νL − s) L u + (ν_o L/4 − 2V/r) v = 0,   (ν_o L/4 − 2A) u + (νL − s) v = 0,   V = Ar + B/r.

Lengths in units of the gap d, time in d²/ν, a = kd, σ = s d²/ν, M = −L (scaled), and

    β = ν_o/(4ν),  G = 2(V/r) d²/ν,  F = 2A d²/ν

(v absorbs no factor; u, v are both in velocity units) give

    (M + σ) M u = a² (βM + G) v,        (1)
    (M + σ) v = −(βM + F) u,            (2)
    u = u' = v = 0 at both walls.        (3)

**Constant-coefficient limit.** Let 1−η → 0 and 1−μ → 0 with (1−μ)/(1−η) bounded (η radius ratio, μ = Ω2/Ω1). Then V/r → Ω1 uniformly, 1/r terms vanish, A/Ω1 = (μ−η²)/(1−η²) =: α stays finite, and M = −d²/dζ² + a² on 0<ζ<1 with G, F, β constants:

    G = 2Ω1 d²/ν,  F = αG,  β = ν̄o G,  ν̄o = ν_o/(8Ω1d²).      (4)

This is also exactly plane Couette flow in a frame rotating about the spanwise axis, for streamwise-independent disturbances (rotation number arbitrary, G = 0 for no rotation). The Taylor number of the source is T = −4AΩ1d⁴/ν² = −FG. The source's own narrow-gap equations are the case where βM is dropped beside F; at μ → 1 they are covered by the same lemma (section 3, last remark).

## 2. Two identities

Let μ_n = n²π² + a², e_n = √2 sin nπζ, u_n = <e_n,u>, and

    W_n = (βμ_n + G)(βμ_n + F).

Let (u,v) ≠ 0 solve (1)-(3) with Re σ ≥ 0. Because u = v = 0 at the walls, the sine coefficients of Mu and Mv are μ_n u_n and μ_n v_n (integrate by parts twice). Hence (2) gives

    v_n = −(βμ_n + F) u_n/(μ_n + σ),

where μ_n + σ ≠ 0. In particular u ≠ 0. Take the inner product of (1) with u. Since u = u' = 0 at the walls, <u, M(Mu)> = |Mu|² = Σ μ_n²|u_n|² and <u,Mu> = Σ μ_n|u_n|². So

    Σ [ μ_n² + σ μ_n + a² W_n/(μ_n + σ) ] |u_n|² = 0.          (5)

(The clamped condition u' = 0 is needed here; M²u itself does not have sine coefficients μ_n²u_n.) Write σ = p + iq, s_n² = |μ_n+σ|² = (μ_n+p)² + q². Real part of (5):

    Σ [ μ_n² + pμ_n + a²W_n(μ_n+p)/s_n² ] |u_n|² = 0.          (6)

Imaginary part of (5), if q ≠ 0, after division by q:

    Σ [ μ_n − a²W_n/s_n² ] |u_n|² = 0.                          (7)

## 3. Lemma and theorem

**Lemma.** Suppose there is μ* ≥ 0 with (μ_n − μ*) W_n ≥ 0 for every n ≥ 1, or that W_n ≤ 0 for every n. Then every eigenvalue with Re σ ≥ 0 is real.

*Proof.* Suppose q ≠ 0. If all W_n ≤ 0, every bracket in (7) is ≥ μ_n > 0, so u = 0, a contradiction. In the other case add (p + μ*) times (7) to (6):

    Σ [ μ_n² + (2p + μ*) μ_n + a² W_n(μ_n − μ*)/s_n² ] |u_n|² = 0.

With p ≥ 0 every bracket is ≥ μ_n² > 0, so u = 0, a contradiction. ∎

(The bracket stays positive for p > −(μ_1+μ*)/2, so the conclusion holds in that larger half-plane; for q ≠ 0 no division by zero occurs.)

**Theorem 1.** Let β ≠ 0, r1 = min(−G/β, −F/β), r2 = max(−G/β, −F/β). If r1 ≤ π² + a², all growing or neutral axisymmetric modes at wavenumber a have real growth rate. If r1 ≤ π² this holds for every a. For β = 0 it holds always.

*Proof.* W_n = β²(μ_n−r1)(μ_n−r2), and μ_n − r1 ≥ 0 for all n. Take μ* = max(r2,0). If r2 ≥ 0, (μ_n−r2)W_n = β²(μ_n−r1)(μ_n−r2)² ≥ 0. If r2 < 0, W_n > 0 and μ*=0 works. For β = 0, W_n = GF is constant: W ≤ 0 is the second case, W ≥ 0 the first with μ* = 0. ∎

**In terms of the source's parameters** (G > 0): r1, r2 are −1/ν̄o and −α/ν̄o.
- T > 0 (α < 0): the roots have opposite signs, r1 < 0. The theorem covers every ν̄o of either sign and every a.
- α = 0, or α > 0 with ν̄o > 0: r1 ≤ 0, covered.
- α > 0 (T < 0) and ν̄o < 0: covered for all a if |ν̄o| ≥ min(1,α)/π², otherwise only for a² ≥ min(1,α)/|ν̄o| − π².
- Plane Couette flow without rotation (G = 0): r1 ≤ 0 if F/β ≥ 0 or r1 = min(0,−F/β) ≤ 0. Always covered.

**Source's narrow-gap equations at μ → 1.** They are (1), (2) with βM + F replaced by F, so W_n = F(βμ_n + G). If F < 0 < G (T > 0): for β ≥ 0 all W_n < 0; for β < 0, μ* = G/|β| gives (μ_n−μ*)W_n = |F||β|(μ_n−μ*)² ≥ 0. Covered for every ν̄o.

**The restriction is not only technical.** At a² = 0.3π², r1 = 1.31π², r2 = 9.5π², β = −96 (ν̄o ≈ −0.0107, α ≈ 0.138) there is a growing complex pair σ = 11.72 ± 22.17i, with u symmetric about mid-gap. This is numerical (two methods, verify.py), not part of the proof. A faster real mode, σ = 740, antisymmetric about mid-gap, coexists.

## 4. Exact stability window at small viscosity

Fix α and ν̄o and let ν decrease: G = λ, F = αλ, β = ν̄oλ, λ = 2Ω1d²/ν > 0.

**Theorem 2.** (a) If α ≠ 1 and −max(1,α)/π² < ν̄o < max(−α,0)/π², with (if ν̄o = 0) α < 0, there is λ0 such that for every λ > λ0 a growing axisymmetric mode exists. More precisely, for ν̄o ≠ 0, a growing mode exists for all large λ iff max(−1/ν̄o, −α/ν̄o) > π² and α ≠ 1. (b) Otherwise no axisymmetric mode with Re σ ≥ 0 exists, for any λ and any a.

*The two forms agree* for ν̄o ≠ 0: if ν̄o > 0 the maximum is max(−1,−α)/ν̄o, exceeding π² iff −α > π²ν̄o; if ν̄o < 0 it is max(1,α)/|ν̄o|, exceeding π² iff |ν̄o| < max(1,α)/π². For ν̄o = 0, W = αλ² and the condition is α < 0 (Rayleigh).

*Proof of (b).* For ν̄o ≠ 0, W_n = β²(μ_n−r1)(μ_n−r2). Either r1 = r2 (α = 1) or r2 ≤ π² < μ_n; in both cases W_n ≥ 0 for all n and a. Then every bracket of (6) is ≥ μ_n² for p ≥ 0, so u = 0. Equation (6) holds for real σ too. For ν̄o = 0, α ≥ 0, W_n ≥ 0 again.

*Proof of (a).* The interval (r1,r2) meets (π²,∞), so choose a > 0 with μ_1 = π²+a² in (r1,r2). (For ν̄o = 0 take any a.) W_n = λ²w_n with w_n independent of λ and w_1 < 0. For σ ≥ 0 let

    E_σ(u) = |Mu|² + σ<u,Mu> + a²λ² Σ w_n|u_n|²/(μ_n+σ),   u ∈ H²_0(0,1).

w_n/μ_n = O(μ_n), so Σ w_n|u_n|²/μ_n is continuous on H¹_0. H²_0 is dense in H¹_0, so there is a fixed φ ∈ H²_0 close to e_1 with Σ w_n|φ_n|²/μ_n < 0. Hence E_0(φ) < 0 for λ > λ0(φ). Let ε(σ) be the minimum of E_σ over |u| = 1. It is attained: w_n is bounded below by some −C, so E_σ(u) ≥ |Mu|² − a²λ²C|u|²/μ_1, and the last sum minus its negative finite part is weakly lower semicontinuous. It is continuous in σ, because E_σ depends continuously on σ, locally uniformly relative to |Mu|² + |u|². ε(0) < 0. For σ large, E_σ(u) ≥ μ_1² − a²λ²C/(μ_1+σ) > 0. So ε(σ0) = 0 for some σ0 > 0. A minimiser u satisfies the Euler-Lagrange equation

    <Mh, Mu> + σ0<h,Mu> + a²λ² Σ w_n h_n u_n/(μ_n+σ0) = 0 for all h ∈ H²_0.

Define v by v_n = −(βμ_n+F)u_n/(μ_n+σ0). Then v ∈ H²∩H¹_0 solves (2), and the equation above is the weak form of (1) with u ∈ H²_0; elliptic regularity gives u ∈ H⁴. So σ0 > 0 is an eigenvalue. ∎

**Comparison with the source's inviscid criterion.** Setting σ = ν = 0 in (2) alone, the source requires (ν_oM/4 + 2A)u = 0, i.e. only the root −α/ν̄o of W, and concludes that with ν̄o < 0 and A < 0 the inviscid flow is always stable. In the present limit the root −1/ν̄o, from the factor βM + G in (1), also counts: for A < 0 the flow at small viscosity is unstable for all −1/π² < ν̄o ≤ 0.

## 5. Lower bound on the viscosity ratio, any radius ratio

Here the gap is arbitrary: Ω(r) = V/r = A + B/r², G(r) = 2Ω(r)d²/ν, F = 2Ad²/ν constant, weight r, <f,g> = ∫ r f̄ g dr, and M = −d²/dr² − (1/r)d/dr + 1/r² + a². Recall β = ν_o/(4ν).

**Theorem 3.** Let both cylinders rotate in the same sense with μ > η², μ ≠ 1 (stable by Rayleigh's criterion). If

    |β| ≤ R(η,μ) := 2 sqrt((μ−η²)(1−η²)) / |1−μ|,

then every axisymmetric mode decays, at every rotation rate and wavenumber. For μ = 1 this holds for every β.

*Proof.* Take Ω1 > 0. Then A > 0 and Ω(r) > 0, so c(r) := Ω(r)/A = 1 + (B/A)/r² > 0 and cF = G. Suppose (u,v) ≠ 0 solves (1)-(3) with p = Re σ ≥ 0. Take <u,(1)>/a² and <cv,(2)>, add, and use the real part. Because u and v vanish at the walls, <u,Mv> = <Mu,v>. The terms with G and cF cancel: Re<u,Gv> − Re<cv,Fu> = 0. This leaves

    |Mu|²/a² + Re<cv,Mv> + p( <u,Mu>/a² + <v,cv> ) = β Re<Mu,(1−c)v>.          (8)

*The second term.* Put v = r q. Then Mv = −r^-2 (r³q')' + a² r q, and

    Re<cv,Mv> = −Re ∫ c q̄ (r³q')' dr + a²∫ r c|v|² dr = ∫ r³c|q'|² dr + ½∫ r³c' (|q|²)' dr + a²∫ r c|v|² dr.

Since r³c' = −2B/A is constant and q = 0 at the walls, the middle integral is zero.

*The right side* is at most |Mu|²/a² + (β²a²/4)∫ r(1−c)²|v|² dr. Insert both in (8):

    ∫ r³c|q'|² dr + a²∫ r [ c − β²(1−c)²/4 ] |v|² dr + p( <u,Mu>/a² + <v,cv> ) ≤ 0.   (9)

The wavenumber has dropped out of the condition. The bracket is ≥ 0 at every r if |β| ≤ 2√c/|1−c| there. With α(r) = 1/c = A/Ω(r) this reads |β| ≤ g(α), g(α) = 2√α/|1−α|. g increases on (0,1) and decreases on (1,∞). If μ < 1, Ω falls outward, so α(r) < 1 is least at the inner wall; if μ > 1, Ω rises outward and α(r) > 1 is largest at the inner wall. In both cases the minimum of g over the gap is g(α1), α1 = A/Ω1 = (μ−η²)/(1−η²). As 1−α1 = (1−μ)/(1−η²), g(α1) = R. So (9) has only nonnegative terms, and ∫ r³c|q'|² = 0. Then q is constant, zero at the walls, so v = 0. Then (8) gives Mu = 0, so u = 0, a contradiction. For μ = 1, c = 1 and the bracket is 1. ∎

**In local terms.** With κ² = 4AΩ (squared epicyclic frequency) and shear rate S = rΩ' = −2B/r² = −2Ω(1−α), g(α(r)) = 2κ/|S|. For Ω ∝ r^-3/2 it is 4/3.

**Equivalent form.** Solving 2s = |β|(1−s²) for s = √α1: for μ < 1, growth needs √α1 < (√(1+β²) − 1)/|β|.

## 6. The bound is exact in the nearly co-rotating narrow-gap limit, and covers finite amplitude there

**Theorem 4.** In the constant-coefficient limit (4) with α > 0, α ≠ 1, let β < 0 be fixed (ν_o opposite in sign to Ω1). A growing axisymmetric mode exists for some rotation rate and wavenumber iff |β| > 2√α/|1−α|.

*Proof.* "Only if": the proof of Theorem 3 with constant c = 1/α, weight 1 and <cv,Mv> = c(|v'|² + a²|v|²). "If": let b = |β|, x = (1+α)/(2α), and choose G = b a² x, F = αG. With y_n = μ_n/a² = 1 + n²π²/a²,

    a²W_n/(μ_n a⁴) = b² (y_n − x)(y_n − αx)/y_n.

Fix φ ∈ H²_0 with |φ| = 1 and let a → ∞. The right side tends to b²(1−x)(1−αx) and is bounded by C(1+n²), while Σ n²|φ_n|² < ∞; also |Mφ|²/a⁴ → 1. By dominated convergence the functional E_σ of section 4 (with these G, F, β) satisfies

    E_0(φ)/a⁴ → 1 − b²(x−1)(1−αx) = 1 − b²(1−α)²/(4α) < 0.

So E_0(φ) < 0 for large a. The part of the proof of Theorem 2(a) after "Let ε(σ) be the minimum" uses only this and that W_n is bounded below; it gives an eigenvalue σ0 > 0. ∎

For β > 0, α > 0 all W_n > 0 and no axisymmetric mode grows (section 4b).

**Theorem 5 (finite amplitude).** In the same limit, for α > 0 and |β| ≤ 2√α/|1−α|, every smooth axisymmetric disturbance (periodic in z, no-slip walls) of any amplitude has E = ½∫(|u_p|² + v²/α) non-increasing, and decaying exponentially if the inequality is strict.

*Proof.* Let x be the radial and z the axial coordinate, u_p = (u,w), ∇ = (∂x,∂z), D_t = ∂_t + u_p·∇, units as before. The odd force ν_o/4 ∂_z curl gives, besides pressure,

    D_t u = −P_x + Δu − β v_zz + Gv,   D_t w = −P_z + Δw + β v_xz,   D_t v = Δv + βΔu − Fu,   u_x + w_z = 0.

Multiply by u, w, cv with c = 1/α = G/F and integrate. Advection and pressure drop out by incompressibility and no slip. ∫(−u v_zz + w v_xz) = ∫(−u v_zz − w_z v_x) = ∫(−u v_zz + u_x v_x) = −∫uΔv = ∫∇u·∇v. Also ∫vΔu = −∫∇u·∇v, and ∫(G − cF)uv = 0. Hence

    dE/dt = −∫|∇u_p|² − c∫|∇v|² + β(1−c)∫∇u·∇v ≤ −∫|∇u_p|² − c∫|∇v|² + |β||1−c| |∇u||∇v|.

|∇u| ≤ |∇u_p|, and the right side is ≤ 0 when β²(1−c)² ≤ 4c, i.e. |β| ≤ 2√α/|1−α|. If strict, it is ≤ −δ(|∇u_p|² + c|∇v|²) for some δ > 0, and Poincaré's inequality gives exponential decay. ∎

**Not proved.** For finite gaps, that growth occurs whenever |β| > R with β < 0 (numerical); and anything for non-axisymmetric modes: the weight c on v alone destroys the cancellation of the pressure term when ∂_θ ≠ 0.
