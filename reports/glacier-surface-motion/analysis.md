# Glacier surface motion · analytic audit, 30 December 2026 IST

The proof incorporates the two corrections below. The three-dimensional ice problem has two horizontal dimensions. The section is an analogue with one horizontal dimension.

## Original problem and two repairs to §0

I used [Bueler v4](https://arxiv.org/pdf/2408.06470v4) (1.1)–(1.2), (1.5)–(1.6), (2.1)–(2.3), (3.2), (3.13)–(3.15), (4.4) and (4.6)–(4.9). The literature comparison in prior.md reports the same quantifiers in the public December source. In particular the boundary vector is the **unnormalized** graph normal per horizontal area, pressure belongs to unrestricted L⁴ and the velocity test space has zero trace only on the bed. Use vertical gravity −g₀e₃, p=4/3, positive fixed μ₀ and νₚ, full Frobenius norm. An interior footprint with a transverse margin has positive bed area and a bounded Lipschitz ice domain. There is no lateral wall. Both surfaces agree with b outside the ball and on the map boundary. Bare-ground velocity is zero. Integrating div(ωu) gives exactly −∫q·∇ω for Φ. In particular Φ[1]=0.

1. **Correct the Fourier bound in the geometric series.** In the direction e₁, reconstruction from an arbitrary symmetric tensor E has column 2Ee₁−tr(E)e₁. For diag(1,−1,−1) the norm ratio is √3. The printed √2 bound is fine on compatible symmetric gradients but cannot be used on arbitrary symmetric errors in 3D. The squared first entry is at most 3 times the sum of diagonal squares, and 4Σᵢ>₁ Eᵢ₁² costs at most twice the off-diagonal Frobenius square. Rotation and Plancherel give √3. Reflection multiplies by at most 12 (each reflected strain is scaled by a diagonal congruence). Therefore 12√3(1+δ)/(1−12√3δ)<32 for δ≤10⁻⁶. Keep K₂=32. At 4/3 and 8 the displayed 190512 before inversion still gives K≤10⁶. The series agrees distributionally on intersections, so L² control of the strain upgrades a W¹˒ᵖ velocity. Vertical integration gives the missing L² velocity. This correction requires no change to the printed slope cutoff.
2. **Recover pressure also for the perturbed weak solution.** The divergence lift (B) works at 4/3 by the same Riesz estimate, explicitly 9·14³(1+2·14)=716184. The forward kernel enforces zero bed, with horizontal divergence |Dₓ|w. Gradient multipliers are bounded also at 2 by Plancherel, and vertical integration handles the low frequency on finite heights. On either bounded cap the residual R(v)=∫S(Du):Dv+g₀v₃ is bounded on bed-zero W¹˒ᵖ by stress growth and vanishes on its solenoidal kernel. Thus R(Bf)=∫πf defines π∈L⁴ for arbitrary f∈Lᵖ and R(v)=∫π div v. No constant ambiguity or mean restriction. This supplies (2.3) even without regularity of the second solution. Strict convexity, the bed condition and (K) give the unique minimizer. For the perturbation, keep |t|‖∇ω‖∞≤10⁻⁶ on the previously flat support and |t|‖ω‖∞<h/2. The margin is unchanged.

## Fixed-domain derivative and dual trace, §§1.1–1.4

Let V=ωχe₃ in a smooth collar strictly inside the flat patch laterally, χ=1 at and near h, zero near the bottom. Use a slightly larger open collar for approximation, since supp ω need not be a smooth domain. Write F=I+t∇V, J=1+tωχ′ and M=F/J. For the Piola push, (Pₜv)∘Tₜ=Mv and its gradient pulls back to ∇(Mv)F⁻¹. Testing against gradients preserves divergence and the trace identity follows from Fᵀnₛ₊ₜω=Jnₛ on top. This eliminates any moving-trace differentiation of a rough uₜ.

For d=Pₜ⁻¹uₜ−u, y=|D(Pₜd)|∘Tₜ and I=∫min(y²,yᵖ), the frozen-u residual differs from zero by ≤C|t|‖φ‖_{W¹˒¹(collar)} by the displayed gradient formula. Its derivative there is a bounded functional on H¹. DS has eigenvalues between 2(p−1)ν and 2ν. Along the stress segment the lower bound is ≥c(1+y)^{p−2}, since the initial transported strain is bounded. Testing with d, absorbing O(t)‖d‖_{W¹˒ᵖ} in Korn and splitting at y=1 gives
I≤C|t|‖y‖ₚ≤C|t|(√I+I^{1/p}).
I>1 would force I^{1−1/p}≤2C|t|. Hence I=O(t²) and wₜ=d/t is bounded in W¹˒ᵖ.

The tested trace ∫ωwₜ,₃(h) is a bounded linear functional there by integrating ∂z(χwₜ,₃) vertically. Weak convergence suffices. The transported symmetric quotient differs from Dwₜ by O(t) in Lᵖ. On E={y>1} its L¹ norm is O(|E|^{1/4}) and |E|=O(t²). The complementary quotient is L² bounded, hence its weak L² limit equals Dŵ distributionally. Use the corrected upgrade above. For a fixed H¹ test the E contribution to the divided stress equation is bounded by
C |t|^{-1} (∫_E yᵖ)^{1/4} |E|^{1/4} ‖D(Pₜφ)∘Tₜ‖_{L²(E)}=o(1).
The powers just cancel. The last norm tends to zero by strong L² convergence to Dφ and absolute continuity. On the complement, the averaged DS converges in measure and is uniformly bounded since μ₀>0. Multiplication against the pulled test strain converges strongly in L² by truncating that fixed test. J→1 uniformly. Thus A(ŵ,φ)=−R′₀(φ) on the bed-zero solenoidal H¹ space with A induced by DS(Du). Bounded base strain and Korn imply coercivity and uniqueness, so the scalar limit holds for the full family. No strong H¹ convergence of quotients was used.

At fixed spatial position the derivative of Pₜv is −Bv with Bv=V·∇v−v·∇V+(div V)v. Indeed div Bv=div(V div v). For smooth local solenoidal tests the transported integral differentiates into −A(Bu,φ)−R₀(Bφ) plus the top integrand times ω. The middle term vanishes since Bφ extends by zero away from the collar and has no bed trace. Locally W²˒⁴×W¹˒⁴ gives a continuous full stress σ and the weak equation gives σe₃=0 by arbitrary top tests. Thus the boundary term is
ℓ(φ)=∫ω(Σ:∇ₕφₕ+g₀φ₃), Σ=σₕₕ.
For H¹ tests interpret the first term by lifting ωΣᵢⱼ to Fᵢⱼ supported in the collar and integrating ∂zFᵢⱼ ∂ᵢφⱼ−∂ᵢFᵢⱼ ∂zφⱼ. This proves continuity without a gradient trace. Shift evaluations downward and mollify at smaller radius on the larger collar. This preserves divergence and gives local H¹ convergence. Only Bφ for those smooth approximants needs a global extension. Consequently u′=ŵ−Bu satisfies A(u′,φ)=−ℓ(φ). The third component of Bu on top is −divₕ(ωU), so

    Q = lim t⁻²(Φ(s+tω)−Φ(s))[tω]
      = ½∫ω² divₕ U − ∫ω u′₃.

Dropping rotation of the normal would double the first term for a trace U=−x in a section. That trace is an algebra control, not a proposed glacier.

## Ripple dual field, §§1.5–1.6

Freeze at the convergence point. Traction and positive viscosity kill vertical shear, so a horizontal eigenbasis exists. Choose phase along its first direction. For ω=a cos(kx₁) supported within radius ρ, lifting ωΣ by a collar cutoff times exp(k(z−h)) and the actual interior stress costs C√k‖a‖₂+Cₐ in H¹. Indeed one derivative of phase or exponential costs k and the vertical L² factor is O(k⁻¹ᐟ²), while stress derivatives are in L². Hence ‖u′‖_{H¹} has the same bound. Constants without subscript use a single fixed larger collar.

Use a complex stream function aχG(y) exp(ikx₁)/(ik²) with y=k(z−h), take its real part and set v=(∂zψ)e₁−(∂₁ψ)e₃. It is exactly solenoidal even for transverse envelopes. Leading strain amplitudes after removing a and the phase are E₁₁=−E₃₃=G′ and E₁₃=(G″+G)/(2i). Put η₂=ν(D₀) and r=1−(2−p)(d₁−d₃)²/[2(|D₀|²+μ₀)] in [p−1,1]. Applying DS gives stress difference 11 minus 33 of 4η₂rG′ and shear η₂(G″+G)/i. The pressure can set 11 to η₂(G‴+G′), cancelling horizontal divergence. The 33 entry then gives the remaining equation

    G⁗+(2−4r)G″+G=0,   G″(0)+G(0)=0,
    η₂[G‴(0)+(1−4r)G′(0)]=1.

The decaying roots obey D²−2√r D+1=0, including the repeated root at r=1. The two boundary rows give G′(0)=0, G(0)=−1/(2η₂√r), reproducing the profile in proof.md. Thus vₕ is identically zero at the top, |ℓ(v)|≤Cₐ/k. The 22 stress in the spatial problem need not vanish. Its transverse derivative hits only the envelope. In arbitrary phase directions the ignored off-diagonals need not vanish.

Use **uncut** leading stress on the supporting columns, including its pressure. Its top traction is exactly ωe₃, bed work is zero, and its divergence after phase cancellation is bounded by Cₐ exp(√r y/2). The slower exponential absorbs polynomial factors at r=1. The weighted integral of |φ|² costs C/k times ‖φ‖²_{H¹} by vertical integration. Cauchy–Schwarz with the weight on both factors therefore costs Cₐ/k in the dual. The strain error has either a slow derivative, giving Cₐ k⁻³ᐟ² in L², or a cutoff discrepancy exponentially far in y. The coefficient error multiplies the leading strain by C(ρ¹ᐟ⁴+|z−h|¹ᐟ⁴). Integrating its square gives the dual bound

    |A(v,φ)−∫ωφ₃| ≤ [Cρ¹ᐟ⁴‖a‖₂ k⁻¹ᐟ²+Cₐ k⁻³ᐟ⁴] ‖φ‖_{H¹}.

Symmetry with φ=u′ and the lift estimate give limsup |∫ωu′₃|≤Cρ¹ᐟ⁴‖a‖₂². Averaging cos² gives ¼∫a² divₕU in Q. First choose ρ small against the strict negative divergence, then a nonzero envelope, then k large and fixed, **then** t small. This also yields Q/∫ω² approaching half the divergence along a diagonal sequence. No threshold wavelength is established.

On that flat support the correction is exactly εΓη₀⁵t⁴∫|∇ω|⁴. The Stokes part is (1−ε)t²(Q+o(1)). Thus each fixed ε∈(0,1) and finite η₀>0 admits a negative pair without any global Lipschitz conjecture. At ε=1 the argument fails. At nonzero base slope b₁ the local quadratic coefficient from the correction includes |b₁|²|∇ω|²+2(b₁·∇ω)². Taking k→∞ at fixed t is also unjustified. Adding mass gives the sufficient strict large-step test in proof.md, with no inference about solvability. On beds with a horizontal ball the consequent (4.8) fails. **If** Conjecture 3.2 holds there at r=4, this contradicts Conjecture 4.2. The premise itself remains unresolved.

## From the slab to a bounded patch, §§2.1–2.3

For general bed-zero test v, ∫v₃=∫(s−1)v·nₛ−∫(z−1)div v. The shifted pressure for surface loading is π+g₀(z−1), so the difference problem compares like pressures with no gauge choice. Do not integrate a constant body load over an infinite layer. Use the compactly supported equivalent surface load there.

At frequency k>0 solve directly for vertical velocity w with viscosity and downward cosine load amplitude one. The longitudinal complex velocity is iw′/k, pressure w‴/k²−w′, transverse velocity zero by its homogeneous bed and shear data. Thus (D²−k²)²w=0, w(0)=w′(0)=0, w″(1)+k²w(1)=0 and 3w′(1)−w‴(1)/k²=−1. Eliminating coefficients of (a+bz)e^{kz}+(c+dz)e^{−kz} gives

    −w′(1)=k²/[2(cosh²k+k²)],
    −w(1)=(sinh k cosh k−k)/[2k(cosh²k+k²)] > 0.

The second row checks the opposite, stabilizing sign for a ripple on a quiescent slab. These are mode identities for the weak response by horizontal Plancherel and uniqueness (or first truncate frequencies away from zero and infinity, then use the trace estimate). Restore g₀/η. The first multiplier is smooth in k² at zero and Schwartz in both map dimensions. Its real kernel integrates to zero and is nonzero, so it has a negative open region off the origin. Convolving with a sufficiently narrow positive smooth unit bump f preserves negativity on a smaller disjoint patch, tested by β≥0 smooth, nonzero and supported there.

For top 1+ζf the Piola pullback gives exactly ζ times the flat load, with the form changing by O(ζ) from the bounded derivatives of f. Uniform coercivity gives O(ζ) velocity and subtraction O(ζ²) error in H¹. On supp β the map is the identity. Hence −∫∇β·U<0 by trace continuity for sufficiently small positive ζ. Fix ζ, keeping slope ≤10⁻⁷.

Join to a fixed-width taper as in §2.3, smooth at the join and linear in radial distance near the margin. The final angle is arctan(10⁻⁷). The taper area is O((1+L)^{d−1}) for fixed width, also for two ends in a section. The squared mixed norm costs this order by vertical trace, Korn and (B). For the difference (w,P) on the common core, the residual for (χw,χP) after subtracting the homogeneous equation tested with χφ is

    ∫ 2η sym(w⊗∇χ):Dφ − 2η Dw:sym(φ⊗∇χ) + P φ·∇χ.

Only the unit transition shell contributes. The gradient-dual norm and ‖w·∇χ‖₂ are ≤C√(E(j+1)−E(j)) with E the squared mixed norm inside radius j. The cutoff pair extends by zero into the infinite bumped layer. Subtract the bed-zero lift of its divergence, test by the solenoidal remainder and then use the lift on pressure. All constants belong to that fixed layer. Thus E(j)≤q E(j+1) for some q<1 independent of L. At fixed j the geometric factor beats either polynomial growth rate. Vertical trace preserves the strict **average** on some finite cap. This gives neither pointwise convergence of derivatives nor a usable size for that cap.

## The edge and the section, §2.4

I checked Maz’ya–Rossmann [MR1](https://arxiv.org/pdf/math-ph/0412073) §2.2 pp. 10–11, §§5.1–5.4, (5.3), Theorems 5.1, 5.3, and [MR2](https://arxiv.org/pdf/math-ph/0602054) §§1.1–1.2, (1.6)–(1.10), Theorem 1.1, §2.3, §3.1 (3.1), §3.2 Theorem 3.2 pp. 13–14. Use the latter **linear** regularity statement. MR1 Theorem 5.3 points to local equations (5.11)–(5.12) and prints a face space for f. MR2 specifies the volume force and the weak problem directly. This uses a cited theorem, not an independent proof of weighted regularity.

**Pencil check.** MR1 §2.2 prints a factor sin(2λθ) for types 0/3. Do not use that product as an exact spectrum. The axial scalar mode with zero value at 0 and zero derivative at θ has cos(λθ)=0 (no λ=0 solution). At θ=π/8, λ=8 the printed sine vanishes but neither the axial nor planar determinant vanishes. This discrepancy is outside the required strip.

For the planar part take stream function r^{λ+1}F(φ), so radial and angular amplitudes are F′ and −(λ+1)F. For λ≠0,±1, the pressure amplitude is [F‴+(λ+1)²F′]/(λ−1) by radial equilibrium. The curl equation gives frequencies λ±1. Two independent clamped functions at φ=0 are sin(λφ)sinφ and sin(λφ)cosφ−λcos(λφ)sinφ. Evaluate the two rows

    F″+(1−λ²)F,    −2λ(λ−1)F′−F‴−(λ+1)²F′.

These are shear and (λ−1) times normal stress. The determinant at zero is −4λ²(λ²−1). At θ its ratio to the initial determinant is cos²(λθ)−λ²sin²θ. No division at exceptional exponents is justified. Instead, for shear c and angular normal d and velocity (a,b), equilibrium and divergence give
a′=c−(λ−1)b, b′=−(λ+1)a, c′=−4λ²a−(λ−1)d, d′=−(λ+1)c.
At zero exponent this rotates (c,d) by −θ. At exponent one it sends them to (c cos 2θ,d−c sin 2θ) starting at zero velocities. Neither map has a kernel at our angle. This also tests possible pressure-only modes.

For λ=x+iy with 0≤x≤3/2 and 0<θ≤π/8, cos(xθ)cosh(yθ)>0 excludes the negative sign of cos(λθ)=±λ sinθ. With positive sign −sin(xθ)sinh(yθ)=y sinθ forces y=0, while 1−(3π/16)²/2>3π/16 excludes the real equation. Strict margins persist on a slightly wider strip, uniformly in θ. The first axial exponent is ≥4. **Adverse case** θ=π/4 admits λ=1, so the same reasoning cannot cover generic transverse edges. MR1 (5.3) and MR2 (3.1) take the first positive real part for odd type sum, giving μ>3/2 here.

**Three-dimensional ice.** Divide both pressure and force by viscosity, using ν=1 throughout MR2. The two smooth open faces are types 0 and 3. The two defining functions with edge arc length form a local chart by transversality, followed by a linear choice of wedge coordinates. The closed circular edge has no vertices. The bed kills all rigid motions and type 3 removes the flux constraint and pressure ambiguity (Theorem 1.1). Check Theorem 3.2 in order.

- (i) Zero divergence, zero face data, volume force in L⁴ and weak load bounded on H¹ by vertical integration on this fixed cap.
- (ii) No vertex pencils. In §2.3 take empty vertex products as one and the vertex-distance scale as a fixed positive constant where there are no vertices. This is the local away-from-vertices convention (compare MR2's edge localization in §4). All W weights here have exponent zero. No artificial seam is introduced.
- (iii) Zero weights give max(2−μ,0)<2/s<2 at s=4 and also s=2.
- (iv) w=q=0 works. In particular div w+g=0 in the required V space. The conclusion is W²˒⁴×W¹˒⁴. If forces and resulting pairs converge in these input and output norms they pass the weak equation and traces, so uniqueness and closed graph give the bounded inverse on this fixed cap.

**Section.** Revolve about an exterior vertical axis with cylindrical radius R bounded away from zero. The two end circles have the same gap, no vertices. Extend (a,w) with no swirl and the same pressure. In the meridian let τ=2D(a,w)−PI. The extra hoop stress is 2a/R−P and the stress-divergence correction to the negative divergence is

    −[τ e_R−(2a/R−P)e_R]/R
      = −∂R(a,w)/R + (a/R²,0) − ∇(a/R).

This identity holds weakly by angular averaging and testing the section equation with R times the averaged meridional test. Swirl derivative terms integrate to zero and the normal has no swirl component, so the full top traction is unchanged. MR2 uses −div u=g=−a/R, and its (1.7) takes f+∇g. Include only the first two extra terms in f. Including the last one there too would double count it.

At s=2 the extra terms and ∇g are in L². At each edge use distance r and angle φ from the bed in straightened coordinates. From a(r,0)=0, angular Poincaré and |∂φa|≤Cr|∇a| yield ∫|a/r|ˢ≤C∫|∇a|ˢ with the same radial Jacobian on each side. The other edge distance is bounded below in that chart. Thus g∈V¹˒ˢ with zero weights and the zero lift satisfies (iv), even at s=2. Pull W²˒²×W¹˒² back in smooth product coordinates and average over the angle, avoiding restriction of arbitrary Sobolev functions to a slice. In two dimensions W¹˒² embeds into L⁴ by chart reflection and the two one-dimensional integrations in proof.md. Now a,w and their first derivatives are in L⁴, hence f∈L⁴, g∈W¹˒⁴ and the angular argument works at s=4. Apply the theorem again and average back. The inverse bound again depends on the fixed geometry.

## Glen law and order of choices, §2.5

Write h=(1+λ²|Dv|²/μ₀)^{(p−2)/2}, τ=2ηDv−PI. On a fixed unit ball around the linear solution in W²˒⁴×W¹˒⁴, Dv and P are bounded in L∞. Then h⁻¹−1 in L∞ and ∇log h=(p−2)λ²Dv:∇Dv/(μ₀+λ²|Dv|²) in L⁴ are O(λ²) with the same Lipschitz order by subtraction. For fixed f=−g₀e₃ the map given by the linear inverse on f/h+τ∇log h is therefore a contraction into that ball for small λ. The product rule gives −div(hτ)=f and hτn=0. Pressure **before** changing length is hP. Convergence in the strong space retains the strict tested sign, and continuity of the surface derivatives now gives a point of negative horizontal divergence.

In physical coordinates X=λx (up to translation), u(X)=λ²v(x), π(X)=λh(x)P(x). Symmetric strain becomes λDv. Full physical stress is λhτ, whose divergence in X cancels the length factor. This keeps the body force, bed and traction conditions and all material constants. Integration by parts against W¹˒ᵖ is valid by approximation on the Lipschitz cap since stress is bounded with L⁴ derivatives. Slopes stay fixed, horizontal divergence scales by λ. Choose the taper and bump first, the finite radius next, then λ to contract and fit inside the ball. Choose ripple support, frequency and amplitude on this scaled copy. No uniform lower bound on the physical divergence, thickness, wavelength or allowable amplitude follows. No claim here for μ₀=0, a sliding bed or a nonflat ripple support.
