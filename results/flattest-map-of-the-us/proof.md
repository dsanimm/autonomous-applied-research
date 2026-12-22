# Proof

Unit sphere S², geodesic distance d. All polygons have great-circle edges. Data are in `data/`; `verify.py` evaluates every numerical condition marked **[C]**. These evaluations use double precision with explicit slack (1e-9 or more), not interval arithmetic.

**Maps and scale.** A map of a region is a continuous, locally bi-Lipschitz, locally one-to-one f into the plane (smooth maps with invertible Jacobian and piecewise smooth homeomorphisms qualify). Its scales lie in [m, M] if m·len(γ) ≤ len(f∘γ) ≤ M·len(γ) for every rectifiable curve γ. For differentiable f these are the bounds on the singular values of the Jacobian. The scale ratio is M/m for the best such m, M.

## 1. The piecewise map (ratio ≤ 1.00715)

Vertices X_k on S² form spherical triangles. In the gnomonic projection about (96°W, 38.5°N) great circles are straight, so the following are planar statements **[C]**: every directed edge occurs at most once, edges used once are exactly the edges of the outline polygon, all triangles are positively oriented, their areas add up to that of the polygon. So the triangles tile the polygon. The polygon contains the Census 1:5,000,000 national outline of the 48 states and DC (`data/us_nation_5m.zip`) **[C]**. It does not contain every point of finer coastlines such as the 1:500,000 layer.

*Definition of f.* On a spherical triangle t, project centrally from the Earth's centre to the flat triangle through its three vertices, then apply the affine map taking these vertices to the tabulated plane points. On a shared edge both definitions project to the same chord and are affine there with equal end values, so f is continuous.

*Scale.* Let h ≤ 1 be the distance from the Earth's centre to the plane of t. At angle ψ from the plane's normal, central projection has scales h/cos ψ (across) and h/cos²ψ (along the radius). On t the distance h/cos ψ to the plane point is at most 1, because that point lies in the triangle, hence in the unit ball. So h ≤ cos ψ ≤ 1, and both scales lie in [h, 1/h]. If the affine part has singular values s₁ ≥ s₂, the scales of f on t lie in [h·s₂, s₁/h]. Hence the ratio is at most max(s₁/h)/min(h·s₂) = 1.007141 **[C]**.

*No overlap.* All image triangles are positively oriented and the image of the outline is a simple closed polygon **[C]**. For a point y off the image edges, the number of image triangles containing y equals the winding number of the image outline about y, which is 0 or 1. So interiors of different image triangles are disjoint. A point y shared by two non-adjacent places would, f being open near interior points, give nearby points covered twice. At the outline itself f is one-to-one because the image outline is simple. An interior point and an outline point with a common image would again give doubly covered points nearby. So f is one-to-one.

## 2. The polynomial map (ratio < 1.010)

Let w = (east, north) be azimuthal equidistant coordinates about the same centre, θ = |w|, and f(w) the polynomial in `polynomial_degree7.json`, evaluated with both coordinates divided by 0.4. The Jacobian on the sphere in orthonormal axes is J_s = J_w·M, M = r rᵀ + k t tᵀ, where r, t are the radial and transverse unit vectors and k = θ/sin θ.

*Lipschitz constant.* For complex f with J_s ↔ (a, b) = (f_z, f_z̄), singular values are |a| ± |b|, and each changes by at most the operator norm of the change of J_s. |J_w(w+h) − J_w(w)| ≤ sup|D²f|·|h|. Write M − I = q(θ)(θ²I − w wᵀ) with q = (θ/sin θ − 1)/θ². For θ < 0.42, q < 0.172, 0 ≤ q′ < 0.02, and the derivative of θ²I − w wᵀ in a unit direction has norm ≤ 2θ. So M has Lipschitz constant ≤ 2θq + θ²q′ < 0.2, and |M| ≤ 1.031. On a cell with half diagonal η, with B a bound for |D²f| there, |J_w| ≤ |J_w(centre)| + Bη. So singular values have Lipschitz constant at most 1.031·B + 0.2·(|J_w(centre)| + Bη) on the cell. `verify.py` uses Λ = 1.06·B + 0.22, which is at least as large whenever |J_w(centre)| + Bη ≤ 1.1. Since M ≥ I, |J_w(centre)| is at most the largest scale at the centre, so an accepted cell has |J_w(centre)| + Bη ≤ H < 1.01, and the condition holds there.
sup|D²f| is bounded by its largest value at the cell centres plus sup|D³f|·η, and sup|D³f| by its largest value at centres plus M₄η. Here η is the half diagonal of a cell and M₄ = Σ|c|n(n−1)(n−2)(n−3)/0.4⁴, n = a+b, bounds the fourth derivative wherever both coordinates are at most 0.4 in size. All cells lie there **[C]**.

*Cover.* Square cells cover the region. A cell is accepted if (largest scale at centre) + Λη ≤ H and (smallest) − Λη ≥ l, with l = 0.9999 and H = 1.00999·l. Otherwise it is split in four, and pieces missing the region are dropped. All cells are eventually accepted **[C]**, so the ratio is ≤ 1.00999.

*No overlap.* On the convex hull of the region in the w-plane, Re f_z − |f_z̄| > 0 **[C]**. For w₁ ≠ w₂ in a convex set and δ = w₂ − w₁ as a complex number, Re((f(w₂) − f(w₁))/δ) = ∫₀¹ Re(f_z + f_z̄·δ̄/δ) ds > 0. So f is one-to-one.

## 3. The lower bound

P is a polygon inside the mainland (or, for the second certificate, inside a filled outline of the mainland and Lake Michigan) **[C]**. Let f be any map of a region containing P, rescaled so that m = 1, and put L = M. A constant L₁ is fixed (1.0063 and 1.0065). If L ≥ L₁ there is nothing to prove, since the bounds obtained are smaller than L₁ **[C]**. **Assume L < L₁.**

**Lemma 1.** Let x be in P, R = d(x, ∂P) < π/2, and L₁ρ < R. For y, z in the closed ball B(x, ρ): d(y,z) ≤ |f(y) − f(z)| ≤ L·d(y,z).

*Proof.* The ball is convex, so the geodesic yz lies in it, giving the upper bound. For the lower bound, lift each ray from f(x) through the local inverses of f, starting at x. A lifted curve is no longer than the ray segment, as m = 1. So while the ray has length < R, the lift stays in a compact part of the open ball B(x,R) and can be continued. Hence every ray lifts up to length R. Lifts depend continuously on the ray, so they define a continuous g on the open plane disk D(f(x), R) with f∘g = id, g(f(x)) = x. Being a local inverse of f, g does not lengthen curves. For y in B(x,ρ), f maps the geodesic xy to a curve of length ≤ Lρ < R, inside D. Both the geodesic and its image under g∘f are lifts of that curve starting at x. Lifts are unique, so g(f(y)) = y. The same holds for z. D is convex, so g maps the segment f(y)f(z) to a curve from y to z of length ≤ |f(y) − f(z)|. ∎

Note that f need not be one-to-one globally.

**Lemma 2 (angles).** After a reflection we may assume f preserves orientation (the local degree is constant on the connected interior of P). Let y₁, y₂, y₃ in B(x,ρ) be positively oriented with distances a, b, c. Let τ = ρ_max/sin ρ_max, where ρ_max is at least every ball radius used, and suppose (L₁τ²a)² < b² + c² and likewise cyclically **[C]**. Then f(y₁)f(y₂)f(y₃) is a positively oriented nondegenerate triangle, and its angle α′ opposite the side a satisfies
A(a, L₁b, L₁c) ≤ α′ ≤ A(L₁a, b, c), with A(a,b,c) = arccos((b² + c² − a²)/(2bc)).

*Proof.* Orientation: write y_i = exp_x(v_i), y_i(s) = exp_x(s v_i), 0 < s ≤ 1. On a ball of radius ρ, exp_x changes lengths by factors in [sin ρ/ρ, 1]. So |v_i − v_j|/τ ≤ d(y_i(s), y_j(s))/s ≤ |v_i − v_j|, and |v_i − v_j| lies between d(y_i,y_j) and τ·d(y_i,y_j). Therefore the distances a(s), b(s), c(s) satisfy (L₁a(s))² ≤ s²(L₁τa)² and b(s)² + c(s)² ≥ s²(b² + c²)/τ², so (L₁a(s))² < b(s)² + c(s)² by hypothesis, and cyclically. By Lemma 1 the image sides a′, b′, c′ then satisfy a′² < b′² + c′² cyclically. That excludes collinear image points, for which a′ = b′ + c′ in some order. The same inequality excludes collinear y_i(s). So both orientations are constant in s. If f is differentiable at x with nonsingular derivative, the two agree for small s. Such points are dense (Rademacher; f is locally bi-Lipschitz), and all inequalities are strict, so x may be moved to one.
Bounds: image sides lie in [a, L₁a], and so on. A increases with a. ∂A/∂b has the sign of −(a² + b² − c²), and similarly for c. The hypothesis makes a² + b² > c² and a² + c² > b² throughout the ranges used. So the extremes are at the stated corners. ∎

**Rotation of chords.** The certificate gives nodes x_n in P and reference points p_n in the plane. For a chord {i,j} let Δ_ij be the angle from p_j − p_i to f(x_j) − f(x_i). It does not depend on the order of i, j. For a certified triangle (i,j,k), positively oriented on the sphere and in the reference **[C]**, with reference angle α at i, Δ_ik − Δ_ij = α′ − α lies in the interval from Lemma 2. Rotate the plane so that a chosen root chord has Δ equal to a chosen constant. Adding intervals along chains of triangles bounds every Δ that is needed. All intermediate intervals lie within (−3, 3), so there is no ambiguity of 2π **[C]**. The largest |Δ| found is 0.062 rad.

**Conclusion.** Let e_ij = (p_j − p_i)/|p_j − p_i| and q_n = f(x_n). The certificate lists

- *cables* {i,j}: the geodesic lies in P **[C]**, so e_ij·(q_j − q_i) ≤ |q_j − q_i| ≤ L d_ij;
- *struts* {i,j}: both ends lie in one ball of Lemma 1 **[C]**, so e_ij·(q_j − q_i) = |q_j − q_i| cos Δ_ij ≥ d_ij cos Δ_ij;

with forces F_ij ≥ 0 that balance at every node: Σ_cables F e − Σ_struts F e = 0 up to a residual r_n **[C]**. Multiply the inequalities by F and add. By balance the left sides cancel, up to |Σ r_n·(q_n − q_0)| ≤ 2Σ|r_n| (nodes are joined inside P by paths shorter than 1.9). Therefore

L · Σ_cables F d ≥ Σ_struts F d cos Δ − 2Σ|r_n|.

The quotient is 1.006024 for the mainland polygon and 1.006349 for the polygon with Lake Michigan **[C]**. ∎

A bound for a sub-region holds for any larger region, since f restricts. So 1.0060 applies to every map of the mainland as drawn in the 1:5,000,000 outline. The value 1.0063 applies to every map of a region containing the second certificate polygon. That polygon was built by filling the gap between shorelines and does not lie inside the union of the Census land and a separately drawn Lake Michigan, so no statement about the lake itself is claimed.
