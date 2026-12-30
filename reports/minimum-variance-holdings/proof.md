# Setting and the dual

N assets, covariance Σ = B V B' + D, B has rows b_i ∈ R^K, V is a fixed positive definite K×K matrix, D = diag(d_i), d_i > 0. w is the minimiser of w'Σw subject to Σw_i = 1, w ≥ 0; λ = w'Σw > 0 its variance.

**Lemma 0.** Let F_N(x) = ½ x'V⁻¹x + ½ Σ_i (1 − b_i·x)₊²/d_i and x_N its unique minimiser. Then w_i = λ(1 − b_i·x_N)₊/d_i, so asset i is held iff b_i·x_N < 1; and λ = 1/(2F_N(x_N)); and Σ_i w_i b_i = λ V⁻¹x_N.

*Proof.* F_N is C¹ and strictly convex and coercive, so x = x_N is the unique solution of V⁻¹x = Σ b_i(1 − b_i·x)₊/d_i. Put s = Σ(1 − b_i·x)₊/d_i. If s = 0 every positive part is 0, so x = 0, but then every positive part is 1: contradiction; so s > 0. Let w_i = (1 − b_i·x)₊/(s d_i): feasible, and V B'w = x/s. Then (Σw)_i = b_i·x/s + d_i w_i = [b_i·x + (1 − b_i·x)₊]/s, which equals 1/s if w_i > 0 and is ≥ 1/s otherwise. These are the KKT conditions with multiplier 1/s; the program is strictly convex, so w is the solution, and λ = Σ w_i(Σw)_i = 1/s. Finally multiply the equation for x by x: x'V⁻¹x = Σ(b_i·x)(1 − b_i·x)₊/d_i = s − Σ(1 − b_i·x)₊²/d_i, so s = 2F_N(x). ∎


# Number of holdings


Assumptions. The loadings are independent copies of b. b has a density on a convex body C ⊂ R^K, between constants 0 < f₀ ≤ f ≤ f₁; 0 ∉ C; 0 < d₀ ≤ d_i ≤ d₁ (dependence on b_i allowed). Let p* be the point of C with least factor variance p'Vp, σ*² = p*'Vp*. k = number held. "≍" : ratio between positive constants independent of N, a.s. for all large N.

**Theorem 3.** a.s. for all large N, c N^{1/(K+1)} ≤ k ≤ c' N^{1/2}, and λ − σ*² ≍ 1/k. Moreover k ≍ N^{1/(K+1)} if C is locally a polyhedral cone at p* and b'Vp* > σ*² for all other b ∈ C; k ≍ N^{2/(K+3)} if ∂C is C² with positive curvature near p*; k ≍ N^{1/2} if p* is in the relative interior of a facet.

*Proof.* Replacing b by V^{1/2}b we may take V = I (assumptions are preserved). Let r = |p*| > 0, R = max_C|b|. Let q = Σw_ib_i ∈ C. By Lemma 0, x_N = q/λ, w_i = (λ − b_i·q)₊/d_i, and
(1) Σ_i(λ − b_i·q)₊/d_i = 1,  λ = |q|² + δ, δ = Σw_i²d_i > 0.
Let g(b) = λ − b·q, D = max_C g, attained at b°; H = {b ∈ C : g > 0}, H' = {b ∈ C : g > D/2}. k is the number of b_i in H. As g(q) = δ, 0 < δ ≤ D. r ≤ |q| ≤ R.

Cap volumes. (2) vol H ≤ C₂D: H lies in a slab of width D/|q| ≤ D/r inside a ball of radius R. (3) vol H ≥ c₁min(D,1)^K: let B(z,ρ) ⊂ C; for τ = min(1, D/(2R²))/2 the set b° + τ(B(z,ρ) − b°) lies in C, and there g ≥ D − τ·2R² > 0. (4) vol H' ≥ 2^{-K}vol H: b ↦ (b + b°)/2 maps H into H' since g is affine. So P(H') ≥ κP(H), κ = 2^{-K}f₀/f₁.

Counting. From (1), as 0 < g ≤ D on H and g > D/2 on H': kD ≥ d₀, and #H'·D ≤ 2d₁. (5)
Vapnik–Chervonenkis relative deviations: there is A such that a.s. for all large N, simultaneously over all half-spaces G (and G ∩ C), P(G) ≥ A log N/N implies ½P(G) ≤ P_N(G) ≤ 2P(G), and P(G) < A log N/N implies P_N(G) ≤ 2A log N/N.

Lower bound. If P(H') ≥ A log N/N, (5), (3), (4) give ½Nκf₀c₁min(D,1)^K ≤ #H' ≤ 2d₁/D, so D = O(N^{-1/(K+1)}) (D ≤ λ + R² ≤ 2R² + d₁ is bounded, so min(D,1) ≥ const·D). Otherwise min(D,1)^K = O(log N/N), which is smaller still. By (5) k ≥ d₀/D ≥ cN^{1/(K+1)}.

Balance. So k exceeds 2A log N eventually, hence P(H) ≥ A log N/N and P(H) ≥ k/(2N); then P(H') ≥ κk/(2N) ≫ log N/N. Thus #H' ≥ ½NP(H') ≥ (κ/2)NP(H) ≥ (κ/4)k, and with (5): k ≍ 1/D and k ≍ N·vol H, i.e.
(6) N·D·vol H ≍ 1, k ≍ 1/D.
Upper bound: k ≍ N vol H ≤ C₂ND·const ≍ N/k, so k = O(N^{1/2}).

Convergence of q. p*·q ≥ λ − D ≥ |q|² − D. As |p*| ≤ |q|, |q − p*|² ≤ 2(|q|² − p*·q) ≤ 2D → 0. Also p*·q ≤ r|q| gives |q| − r ≤ D/|q|, so λ − r² = (|q| − r)(|q| + r) + δ = O(D) = O(1/k); and λ − r² ≥ δ ≥ d₀Σw_i² ≥ d₀/k. Hence λ − σ*² ≍ 1/k.

Shapes: by (6) it suffices to find vol H.
*Vertex.* C ⊂ p* + T with T a closed pointed cone and z·p* ≥ c|z| on T (compactness; hypothesis b·p* > r²). For q close to p*, z·q ≥ (c/2)|z| on T, so b° = p* and H ⊂ {p* + z : |z| ≤ 2D/c}: vol H ≤ CD^K. With (3), vol H ≍ D^K and k ≍ N^{1/(K+1)}.
*Curved.* H is the cap of C of thickness D/|q| ≍ D in direction q → p*, touching ∂C at b° → p* (p* is the unique minimiser of b·p* on C, by positive curvature and convexity), and H shrinks to p*. Near p* there are 0 < ρ₁ < ρ₂ so that at each boundary point the inner tangent ball of radius ρ₁ is in C and C is locally in the tangent ball of radius ρ₂. Caps of thickness h of a ball of fixed radius have volume ≍ h^{(K+1)/2}. So vol H ≍ D^{(K+1)/2}, D^{(K+3)/2} ≍ 1/N, k ≍ N^{2/(K+3)}. (For K = 1 read ∂C as a point; every case gives N^{1/2}.)
*Facet.* Near p*, C ∩ B(p*,3ρ) = {n·b ≥ h} ∩ B(p*,3ρ), n a positive multiple of p*. Let q̃ = q + (δ/|q|²)q, so q̃·q = λ. For large N n·q > 0, so n·q̃ ≥ n·q ≥ h and q̃ ∈ C ∩ B(p*,ρ). In the hyperplane {b·q = λ}, C contains the part of the (K−1)-ball of radius ρ around q̃ satisfying n·b ≥ h, which is at least half of it: section area ≥ a₀ > 0. The cone from b° over this section lies in the closure of H, has height D/|q|, so vol H ≥ a₀D/(KR). With (2) vol H ≍ D, ND² ≍ 1, k ≍ N^{1/2}. ∎

Both extremes of the general bounds are therefore attained.
