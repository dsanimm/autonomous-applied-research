# Proofs

## 0. Setting

z ≥ 0 is depth, u(z) the complex horizontal wind-driven current, K(z) > 0 the eddy viscosity divided by the Coriolis parameter f > 0 (southern hemisphere: complex conjugate). Steady balance: (K u')' = i u. Put s = −K u' (downward momentum flux; s(0) is the wind stress) and a = 1/K:

    s' = −i u,   u' = −a s.                                        (1)

Assumptions: K is measurable, K and 1/K are bounded on bounded depth intervals, u and s are absolutely continuous, not identically zero, and u, s → 0 as z → ∞. The deflection angle is α = −arg(u(0)/s(0)): the current lies α to the right of the stress. "Contrast ≤ Q" means sup K ≤ Q inf K.

Define W = e^{iπ/4} u/s, so α = 45° − arg W(0). For constant K, W = 1/√K and α = 45°.

**Lemma 1.** For every z: s(z)u(z) ≠ 0, −45° < arg W(z) < 45°, and |u|, |s| are nonincreasing in z.
*Proof.* By (1), (s̄u)' = i|u|² − a|s|². Since s̄u → 0, s̄(z)u(z) = ∫_z^∞ (a|s|² − i|u|²). Neither u nor s vanishes identically on [z,∞) (by (1) the other would vanish too, then both everywhere), so s̄u has positive real and negative imaginary part. Thus arg(u/s) ∈ (−90°,0). Also (|s|²)' = 2 Im(s̄u) ≤ 0 and (|u|²)' = −2a Re(s̄u) ≤ 0. ∎

*Uniqueness.* s₁u₂ − s₂u₁ is constant by (1). For two decaying solutions it is 0, so they are proportional and α is well defined.

*Existence for the profiles used.* Let ∫₀^∞ a dz = ∞ (true if K is nonincreasing, or bounded). For Z > 0 take the solution on [0,Z] with s(0)=1 and W(Z) = 1 (real). Then s̄u(z) = s̄u(Z) + ∫_z^Z(a|s|² − i|u|²) again has argument in [−90°,0], so |s| ≤ 1 and |u| is nonincreasing. Moreover |u(0)| is bounded for all Z ≥ 1: since |s| ≤ 1, |u(z) − u(0)| ≤ ∫₀¹a =: c on [0,1], and s(1) = 1 − i∫₀¹u, so |u(0)| ≤ 2 + c. A subsequence as Z → ∞ converges locally uniformly to a solution on [0,∞) with s(0)=1, |s|, |u| nonincreasing and s̄u in the same closed sector. As s̄u is bounded, (s̄u)' = i|u|² − a|s|² gives ∫|u|² < ∞ and ∫a|s|² < ∞, hence u → 0 and s → 0. For nondecreasing unbounded K the decay of s is an assumption.

**Lemma 2 (cutting off the deep part).** For Z > 0 and any ω_Z > 0 let W_Z be the value at z = 0 of e^{iπ/4}u/s for the solution of (1) on [0,Z] with e^{iπ/4}u/s = ω_Z at z = Z. Then W_Z → W(0) as Z → ∞, for any choice of ω_Z.
*Proof.* Let (s₁,u₁) be the decaying solution and (s₂,u₂) the cut-off one, s₁(0)=s₂(0)=1. As above |s₂|,|u₂| are nonincreasing on [0,Z]. Constancy of s₁u₂ − s₂u₁ gives u₂(0) − u₁(0) = s₁(Z)u₂(Z) − s₂(Z)u₁(Z), so |u₂(0) − u₁(0)| ≤ |s₁(Z)||u₂(0)| + |u₁(Z)|. Since s₁(Z), u₁(Z) → 0, first |u₂(0)| stays bounded, then the right side → 0. ∎

**Riccati equation.** Let t = Z − z increase upward. From (1),

    dW/dt = e^{iπ/4}(a − W²).                                       (2)

On [0,Z], W(0) depends continuously on a in L¹(0,Z) and on the starting value (solutions of the linear system (1) do, and s ≠ 0 at the top). Any bounded a can be approximated in L¹ by step functions with values in the same range, monotone if a is. **So bounds on arg W(0) that form a closed set need only be proved for step functions a and real starting values.** Then W is piecewise analytic in t. Im W has finitely many sign changes, except on intervals where W is constant (W² = a).

At a real point W = x: d(Im W)/dt = (a − x²)/√2.                    (3)

**The certificate.** For b > 0 let m_b(W) = (W−√b)/(W+√b), J_b = ln|m_b| − arg m_b. Note |m_b| < 1 for Re W > 0, and Im m_b has the sign of Im W because Im m_b = 2√b Im W/|W+√b|². Since d(ln m_b)/dW = 2√b/(W²−b) and (1+i)e^{iπ/4} = √2 i,

    dJ_b/dt = Re[(1+i)·2√b e^{iπ/4}(a−W²)/(W²−b)]
            = −2√(2b) Im[(a−b)/(W²−b) − 1]
            = 2√(2b) (a−b) Im(W²)/|W²−b|².                          (4)

With Re W > 0, Im(W²) has the sign of Im W. Hence:

* (L) while Im W < 0 and a ≥ b, J_b does not increase;
* (U) while Im W > 0 and a ≤ b, J_b does not increase.

In (L) use arg m_b ∈ [−π,0], in (U) arg m_b ∈ [0,π]; both are continuous along the arc. If W = √b then J_b = −∞ and the inequalities below hold trivially at an end point; at a starting point it is excluded where noted.

**Angle formula.** If m = m_b(W), then W/√b = (1+m)/(1−m), so tan arg W = 2 Im m/(1−|m|²).             (5)

For ℓ ≥ 0 put
 A(ℓ) = sup_{0<y<π} sin y/sinh(y+ℓ), B(ℓ) = max_{π≤y≤2π} (−sin y)/sinh(y+ℓ).
Both decrease in ℓ. A(0) = 1. B(0) = 0.027876…, attained where tan y = tanh y, y = 3.92660…, and arctan B(0) = 1.59670°.

An *excursion* is a maximal time interval on which Im W ≠ 0 ("lower" if negative, "upper" if positive).

## 1. Monotone profiles

**Theorem 1.** Let K have contrast ≤ Q, 1 < Q < ∞, and ℓ = ln((√Q+1)/(√Q−1)).
 (a) K nonincreasing with depth: 45° − arctan B(ℓ) ≤ α ≤ 45° + arctan A(ℓ).
 (b) K nondecreasing with depth: 45° − arctan A(ℓ) ≤ α ≤ 45° + arctan B(ℓ).
Every angle in these closed intervals occurs for some two-layer profile (uniform layer over a uniform deep layer, contrast Q). Without a bound on the contrast, (a) α ≥ 43.4033° and (b) α ≤ 46.5967°, and these constants cannot be improved.

*Proof of (a).* Here a is nonincreasing in t (upward). Use step functions and start at depth Z with W = √a₀, a₀ the deepest value.

*Step 1. Every lower excursion starts at a real x₀ ≤ √a₀.*
Initially W = √a₀ rests until a first drops; then W² > a and by (3) a lower excursion starts, with x₀ = √a₀. Consider any lower excursion from x₀ (time t₀) to a real x₁ (time t₁). Let c = a(t₁−). By (3), x₀ ≥ √a(t₀+) ≥ √c and x₁ ≤ √c. If x₀ = √c then a = c throughout and W would rest, so x₀ > √c. On the excursion a ≥ c, so (L) with b = c gives, with arg m_c = 0 at the start and −π at the end,

    (√c−x₁)/(√c+x₁) ≤ e^{−π}(x₀−√c)/(x₀+√c).                        (6)

Next either W rests, or a lower excursion starts from x₁ ≤ √c ≤ √a₀, or an upper one starts. After a rest W² = a, and since a only drops the next excursion is lower and starts at √a ≤ √a₀. So an upper excursion can only follow a lower one directly, starting at x₁. Let it run from t₁ to t₂, end at x₂, and let c' = a(t₁+) ≤ c. On it a ≤ c', and x₁ ≤ √c' by (3). If x₁ = √c', then either a stays c' and W rests or a < x₁² and W goes down, so there is no upper excursion; thus x₁ < √c'. If x₂ ≤ √c' then x₂ ≤ √a₀. Otherwise (U) with b = c' (arg π at the start, 0 at the end) gives

    (x₂−√c')/(x₂+√c') ≤ e^{−π}(√c'−x₁)/(√c'+x₁) ≤ e^{−π}(√c−x₁)/(√c+x₁)
                      ≤ e^{−2π}(x₀−√c)/(x₀+√c) ≤ e^{−2π}(x₀−√c')/(x₀+√c'),   (7)

because (g−x)/(g+x) increases and (x−g)/(x+g) decreases in g. So x₂ < x₀ ≤ √a₀. After x₂, by (3), x₂ ≥ √a(t₂−) ≥ a later √a, so the next excursion, if any, is lower and starts at x₂ (or at a rest value ≤ √a₀). Induction proves Step 1.

*Step 2. Top value in a lower excursion.* Let b = a at the top, m = m_b(W) = ρe^{−iφ}, φ ∈ (0,π). (L) gives ln ρ + φ ≤ ln[(x₀−√b)/(x₀+√b)] ≤ ln[(√a₀−√b)/(√a₀+√b)] ≤ −ℓ since a₀/b ≤ Q. So ρ ≤ e^{−(φ+ℓ)} and by (5)
 0 ≥ tan arg W = −2ρ sin φ/(1−ρ²) ≥ −sin φ/sinh(φ+ℓ) ≥ −A(ℓ).

*Step 3. Top value in an upper excursion.* With c' as in Step 1 and m = m_{c'}(W) = ρe^{iψ}, ψ ∈ (0,π), (U) and the last three members of (7) give ln ρ − ψ ≤ −π + ln[(√c'−x₁)/(√c'+x₁)] ≤ −2π + ln[(x₀−√c')/(x₀+√c')] ≤ −2π − ℓ. With y = 2π − ψ ∈ (π,2π): ρ ≤ e^{−(y+ℓ)} and
 0 ≤ tan arg W ≤ 2ρ sin ψ/(1−ρ²) ≤ (−sin y)/sinh(y+ℓ) ≤ B(ℓ).

As α = 45° − arg W(0), (a) follows for cut-off step profiles, hence in general by Lemma 2 (with ω_Z = √a of the deepest step) and approximation.

*Proof of (b).* Let a be nondecreasing in t and X = 1/W. By (2), dX/dt = e^{iπ/4}(1 − aX²). With dτ = a dt and b = 1/a, dX/dτ = e^{iπ/4}(b − X²): this is (2) with b nonincreasing, the same contrast, and start X = √b if W = √a. So arg X = −arg W obeys the bounds of (a), which is (b). (In general K(z) and K*(ζ) = 1/K(z), ζ = ∫₀^z dz'/K(z'), have deflection angles adding to 90°.)

*Sharpness.* Put a = Q in the deep layer and a = 1 in the upper layer of thickness h. Then W starts at √Q and m₁(W(0)) = e^{−ℓ}e^{−y(1+i)}, y = √2 h. By (5), tan arg W(0) = −sin y/sinh(y+ℓ). As y runs over [0,2π], α runs continuously over the whole interval in (a). Inverting the values of a gives (b).

*No bound on the contrast.* In Steps 1–3 the cut-off profile has some finite contrast, so arg W_Z ≤ arctan B(ℓ) < arctan B(0), and Lemma 2 gives arg W(0) ≤ arctan B(0). Letting Q → ∞ in the two-layer example shows that the constant is best possible. ∎

**Remark (finite depth).** Let the water have depth H with u(H) = 0 and K nondecreasing with depth. Then X = s/(e^{iπ/4}u) starts at +∞. Start instead from a real X₀ > √b₀: Steps 1–3 hold with √a₀ replaced by X₀ (the first excursion is lower and starts at X₀), giving arg X ≤ arctan B(0); let X₀ → ∞. So α ≤ 46.5967° also here, and constant K with a no-slip bottom reaches it. Likewise α ≥ 43.4033° if K is nonincreasing with depth and the stress vanishes at depth H. The other two combinations are not covered: with a no-slip bottom, constant K gives every angle from near 0° (shallow) upward.

**Remark (atmosphere).** For wind U(z) above a no-slip ground with geostrophic wind G, ψ = U − G solves the same equation with z = height and ψ(0) = −G. The near-surface wind has the direction of ψ'(0) = −s(0)/K, so its angle to G is arg(s(0)/ψ(0)) = α. All statements hold with "depth" read as "height".

## 2. Comparison with prior work (Weidelt 1995) for arbitrary profiles with bounded contrast

**Theorem 2.** Let K have contrast ≤ Q, 1 < Q < ∞, with no other restriction. Put q = √Q, κ = coth(π/2), let p be the positive root of p² + κ(q−1)p − q = 0, and ℓ* = ln((q+p)/(q−p)). Then |α − 45°| ≤ arctan A(ℓ*), and both ends are attained by profiles that alternate periodically between two values of ratio Q.

*Proof.* Scale so that 1 ≤ a ≤ Q (replace z by λz, K by λ²K; α is unchanged). With ε = e^{−π}, κ = (1+ε)/(1−ε), the quadratic is equivalent to

    (1−p)/(1+p) = e^{−π}(q−p)/(q+p).                                 (8)

At p = 0 the left side of the quadratic is negative, at p = 1 it is (κ−1)(q−1) > 0, so 0 < p < 1. Put P = q/p > q. Then |m_Q(p)| = (q−p)/(q+p) = m₁(P) = e^{−ℓ*} and m_Q(P) = (1−p)/(1+p) = |m₁(p)|.

*Claim: all real values taken by W lie in [p,P].* The start √a ∈ [1,q] does. An upper excursion starts at x₀ ∈ [p,P] with x₀ ≤ q by (3). If x₀ = q then (3) forces a = Q, where W rests, so x₀ < q. As a ≤ Q, (U) with b = Q shows that its real end x₂ satisfies x₂ ≤ q or m_Q(x₂) ≤ e^{−π}|m_Q(x₀)| ≤ e^{−π}|m_Q(p)| = m_Q(P), so x₂ ≤ P; and x₂ ≥ √a ≥ 1 > p by (3). A lower excursion starts at x₀ > 1, and as a ≥ 1, (L) with b = 1 shows x₁ ≥ 1 or |m₁(x₁)| ≤ e^{−π}m₁(x₀) ≤ e^{−π}m₁(P) = |m₁(p)|, so x₁ ≥ p; and x₁ ≤ √a ≤ q < P. Rest values are √a ∈ [1,q].

*Angle.* In an upper excursion let m_Q(W) = ρe^{iψ}. (U) gives ln ρ − ψ ≤ ln|m_Q(x₀)| − π ≤ −ℓ* − π. With y = π − ψ, ρ ≤ e^{−(y+ℓ*)} and (5) gives tan arg W ≤ sin y/sinh(y+ℓ*) ≤ A(ℓ*). In a lower excursion let m₁(W) = ρe^{−iφ}: ln ρ + φ ≤ ln m₁(x₀) ≤ −ℓ*, so tan arg W ≥ −A(ℓ*). Pass to the limit as before.

*Attained.* With constant a = b, m_b is multiplied by e^{−(1+i)√(2b) t}. Going upward from p with a = Q for time π/√(2Q) leads to P by (8), then with a = 1 for time π/√2 back to p. This periodic W belongs to a solution of (1) on [0,∞). By (|s|²)' = 2Im(s̄u) < 0 almost everywhere, s is multiplied over one period by a factor of modulus < 1, and u = e^{−iπ/4}Ws likewise, so it is the decaying solution. Placing the surface inside an a = Q layer (or an a = 1 layer) at the maximising y gives tan arg W = ±A(ℓ*). Each full layer has thickness π√(K/2), that is (π/2)√(2K_dim/f) in dimensional form. ∎

**Corollary (contrast needed for a given angle).** Let 0 < α < 90°, α ≠ 45°, and let ℓ > 0 solve A(ℓ) = tan|α − 45°| (unique, as A decreases continuously from 1 to 0). Any profile with deflection angle α has contrast at least

    Q_min(α) = [coth(ℓ/2) tanh((π+ℓ)/2)]²,

and this is attained. Two uniform layers need coth²(ℓ/2), at most coth²(π/2) = 1.1890 times as much.
*Proof.* A(ℓ*) increases with Q: larger Q enlarges the class, and the map is injective by the next formula. If e^{−ℓ} = (q−p)/(q+p), then q/p = coth(ℓ/2), and by (8) (1−p)/(1+p) = e^{−(π+ℓ)}, so p = tanh((π+ℓ)/2) and q = p coth(ℓ/2). For two layers use Theorem 1 with coth(ℓ/2) = √Q; the ratio is coth²((π+ℓ)/2) ≤ coth²(π/2). (By symmetry of the bounds, two-layer profiles of either order cover both signs of α − 45°.) ∎
