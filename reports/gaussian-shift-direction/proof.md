# Setting

r ~ N(0,P), P = diag(a², b²), 0 < b ≤ a (a = major standard deviation), u(θ) = (cos θ, sin θ), T > 0, l > 0.
V(θ) = P(‖r + T u(θ)‖ > l). By symmetry it is enough to take θ in [0, π/2]; θ = 0 is the major axis.
Write f for the density of r, k(φ) = cos²φ/a² + sin²φ/b², and (when T < l) s = l² − T² > 0.

# Theorem 1 (major axis is worst)
If l² ≥ T² + 4a² then V is nonincreasing on [0, π/2], strictly decreasing if b < a. So θ = 0 maximises V.

**Polar form.** Put r = r(cos φ, sin φ), ω = φ − θ. Then ‖r + Tu‖ > l iff r² + 2rT cos ω − s > 0 iff r > R, with
R = −T cos ω + √(T²cos²ω + s) = √s · e^{−D}, D = asinh(T cos ω/√s).
Since ∫_R^∞ r e^{−kr²/2} dr = e^{−kR²/2}/k,
V(θ) = (1/2πab) ∫_0^{2π} e^{−k(φ)R²/2}/k(φ) dφ.
Pair φ with φ+π: k is unchanged and D changes sign. With κ(φ) = s k(φ)/2, d(ω) = asinh(T|cos ω|/√s) and
A(κ,d) = [exp(−κe^{2d}) + exp(−κe^{−2d})]/κ,
V(θ) = C ∫_{θ−π/2}^{θ+π/2} A(κ(φ), d(φ−θ)) dφ, C = s/(4πab) > 0. (1)

**Mixed derivative.** ∂A/∂d = 2[e^{−2d}exp(−κe^{−2d}) − e^{2d}exp(−κe^{2d})], so
∂²A/∂κ∂d = 2[e^{4d}exp(−κe^{2d}) − e^{−4d}exp(−κe^{−2d})].
This is ≤ 0 iff 8d ≤ κ(e^{2d} − e^{−2d}), i.e. κ ≥ 4d/sinh(2d). As sinh(2d) ≥ 2d (strictly for d > 0), κ ≥ 2 is enough, with strict
inequality for d > 0. Because k ≥ 1/a², κ(φ) ≥ s/(2a²) ≥ 2 for every φ when s ≥ 4a².

**Derivative in θ.** The integrand in (1) is π-periodic in φ, and smooth on ω in [−π/2, π/2] with d depending on cos ω ≥ 0 there. Write
A_d for ∂A/∂d. At ω = ±π/2 the integrand has equal values, so differentiating (1) leaves no end terms:
V′(θ) = −C ∫_{−π/2}^{π/2} A_d(κ(θ+ω), d(ω)) d′(ω) dω
 = C ∫_0^{π/2} (−d′(ω)) [A_d(κ(θ+ω), d(ω)) − A_d(κ(θ−ω), d(ω))] dω,
because d is even and d′ odd. On (0, π/2), −d′ > 0. Also
κ(θ+ω) − κ(θ−ω) = (s/2)(1/b² − 1/a²)[sin²(θ+ω) − sin²(θ−ω)] = (s/2)(1/b² − 1/a²) sin 2θ sin 2ω ≥ 0.
Both arguments are ≥ 2, where A_d is nonincreasing in κ. So the bracket is ≤ 0 and V′(θ) ≤ 0, strictly on (0, π/2) if b < a. ∎

# Corollary 2 (all shifts up to length T)
Under l² ≥ T² + 4a², P(‖r + δ‖ > l) ≤ V(0) for every fixed δ with ‖δ‖ ≤ T, hence for every random δ independent of r with ‖δ‖ ≤ T.
Proof. Anderson's inequality (1955): the mass a centred Gaussian gives to a disc does not increase as the disc centre moves out along a ray.
So P(‖r+δ‖ > l) ≤ P(‖r + Tδ/‖δ‖‖ > l) ≤ V(0). For random δ, condition on δ. ∎

# Theorem 3 (test by risk level)
If the risk computed along the major axis satisfies V(0) ≤ P(‖r‖ > 2a), then l² ≥ T² + 4a² and the major axis is worst.
In particular V(0) ≤ 2Q(2) = 0.04550 is enough for every b, where Q is the standard normal tail.
Proof. Fix T and let l₁² = T² + 4a². At l = l₁ we have s = 4a² and κ ≥ 2. For κ ≥ 1, ∂A/∂d ≥ 0, since that is
κ sinh 2d ≥ 2d; it is strict for d > 0. So by (1), at s = 4a² held fixed, V(0) is strictly larger for this T > 0 than for T = 0, where it equals
P(‖r‖ > 2a). V(0) strictly decreases in l. If l < l₁, then V(0) > P(‖r‖ > 2a), a contradiction. Finally P(‖r‖ > 2a) ≥ P(|r₁| > 2a) = 2Q(2). ∎

Use in the HRB equation. The equation is Σ_i P(‖F_i‖ > HRB − b_i)·P(H_i) = P_Alloc, all terms nonnegative. So each term obeys
P(‖F_i‖ > HRB − b_i) ≤ P_Alloc/P(H_i). If P(H_i) ≥ P_Alloc/0.0455 (2.2·10⁻⁶ for P_Alloc = 10⁻⁷), mode i satisfies Theorem 3.

# Theorem 4 (short shifts: exact threshold)
Let b < a, κ₀ = l²(1/b² − 1/a²)/4, ρ = (a² − b²)/(a² + b²). As T → 0, V(θ) = V|_{T=0} + ½T²(h₁cos²θ + h₂sin²θ) + o(T²), and
h₁ > h₂ iff I₁(κ₀)/I₀(κ₀) > ρ. The ratio I₁/I₀ increases strictly from 0 to 1, so there is one threshold l₀(a,b): for l < l₀ the minor axis
is worst and for l > l₀ the major axis is worst, for all small enough T.
Proof. The mass in the disc is M(c) = ∫_{‖x‖<l} f(x−c)dx (sign of c irrelevant). Its Hessian at 0 is ∫_{‖x‖<l} ∂_i∂_j f = l∮ ∂_i f n_j dψ
(divergence theorem). Off-diagonal entries vanish by symmetry, and ∂_i f = −x_i f/a_i² with x_i = l n_i. As V = 1 − M,
h₁ = (l²/a²)∮ f cos²ψ dψ, h₂ = (l²/b²)∮ f sin²ψ dψ. On the circle f = const·e^{κ₀cos 2ψ}, so the integrals are proportional to
I₀+I₁ and I₀−I₁ at κ₀. Thus h₁ > h₂ iff b²(I₀+I₁) > a²(I₀−I₁) iff I₁/I₀ > ρ. V is smooth and even in each
component of the shift, so it is a smooth function of (T²cos²θ, T²sin²θ). Hence dV/d(cos²θ) = ½T²(h₁−h₂) + O(T⁴) uniformly in θ, and for small T
its sign is that of h₁ − h₂ for every θ, which puts the maximum exactly on an axis. ∎

**The 4 in Theorem 1 cannot be lowered if it must serve all b ≤ a.** Let l² = C a² with C < 4. I₁(κ)/I₀(κ) ≤ κ/2 gives
I₁/I₀ ≤ C(a²−b²)/(8b²), and this is < ρ iff C(a²+b²) < 8b², true for b close enough to a. Then the minor axis is strictly worse for all small T,
and l² ≥ T² + C′a² holds for any C′ < C and small T. ∎

# Theorem 5 (T ≥ l: reversed)
If T ≥ l and b < a, V is strictly increasing on [0, π/2]: the major axis is the LEAST risky direction and the minor axis the worst.
Proof. M(θ) = ∫_{‖x‖<l} f(Tu + x)dx. With u′ = (−sin θ, cos θ), the divergence theorem gives
M′(θ) = Tl ∮ f(p) sin α dα, p = Tu + l(cos α u + sin α u′).
Put m = (1/a²+1/b²)/4 and Δ = (1/b²−1/a²)/4 > 0. Then f(p) = (2πab)⁻¹exp(−m‖p‖² + Δ(p₁²−p₂²)). As a complex number
p = e^{iθ}(T + le^{iα}); let (T + le^{iα})² = X + iY, so p₁² − p₂² = X cos 2θ − Y sin 2θ and Y = 2l sin α (T + l cos α).
‖p‖ and X are even in α, Y is odd. Pairing α with −α,
M′(θ) = −(Tl/πab) ∫_0^π sin α · exp(−m‖p‖² + ΔX cos 2θ) · sinh(ΔY sin 2θ) dα.
For T ≥ l, Y > 0 for almost all α in (0, π), so M′ < 0 on (0, π/2) and V′ > 0. ∎

# Theorem 6 (long shifts at fixed s = l² − T²)
Let b < a, s fixed, T → ∞. If s < a² + ab + b² the minor axis beats the major axis for all large T; if s > a² + ab + b² the reverse holds.
Proof. The event is cos ω > (s − r²)/(2Tr), ω the angle between r and u. V differs from P(cos ω > 0) = ½ by the signed mass between ω = ±π/2 and
the shifted boundary. For given r, with x = (s−r²)/(2Tr), the boundary moves by arcsin(min(1,|x|)) ≤ (π/2)|x| on each side, so the angular set
has measure at most π|s−r²|/(2Tr). Multiplied by T·f·r ≤ const·r·e^{−r²/2a²} this is bounded by an integrable function of r. By dominated convergence
T(V − ½) → −½ ∫_{−∞}^{∞} (s − q²) f(q u′) dq = (√(2π)/(4πab)) (σ³ − sσ), σ = (u′ᵀP⁻¹u′)^{−1/2}.
For the major axis σ = b, for the minor axis σ = a. Minor is worse iff a³ − sa > b³ − sb iff s < a² + ab + b². ∎
