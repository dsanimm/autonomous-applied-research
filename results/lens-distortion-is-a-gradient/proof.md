# Proof

**Setup.** x ∈ R², r=|x|, s=r², q=(p2,p1), Q=|q|, g(s)=1+k1 s+k2 s²+k3 s³. OpenCV's map
x' = x g + 2p1xy + p2(r²+2x²), y' = y g + p1(r²+2y²) + 2p2xy is, in vector form,

F(x) = g(s) x + 2(q·x) x + s q.   (check: first component 2(p2x+p1y)x + p2 r²; second 2(p2x+p1y)y + p1 r².)

Write L=g(s), R'=d(r g(r²))/dr = g+2s g'(s).

## 1. Gradient structure
Let Φ(x) = ½∫₀^s g(t)dt + (q·x)s. Since ∇s=2x, ∇Φ = g x + s q + 2(q·x)x = F. So DF = H, the Hessian of Φ, is symmetric:
H = (L+2q·x) I + 2g' xxᵀ + 2(xqᵀ+qxᵀ).
This holds for any continuously differentiable radial factor g (e.g. OpenCV's rational factor, away from poles).

## 2. Smallest determinant on a circle
For r>0 put u=x/r and q = a u + b u⊥, a²+b²=Q². In the basis (u,u⊥)
H = [[R'+6ra, 2rb],[2rb, L+2ra]], so
D(r,a) = det H = (R'+6ra)(L+2ra) − 4r²(Q²−a²) = 16r²a² + 2r(R'+3L)a + R'L − 4r²Q².
As x runs over the circle, a takes every value in [−Q,Q]. D is a convex quadratic in a with vertex a₀=−(R'+3L)/(16r). Let h(r)=min D over a∈[−Q,Q], h(0)=1.
- If −Q ≤ a₀ ≤ Q: h = R'L − 4r²Q² − (R'+3L)²/16 = [(R'−L)(9L−R') − 64r²Q²]/16.
- If a₀<−Q: h=D(r,−Q)=(R'−6rQ)(L−2rQ).
- If a₀>Q (needs R'+3L<0): h=D(r,Q)=(R'+6rQ)(L+2rQ). This case does not occur at or before the radius R* below (step 3).

Define R* = sup{R : h ≥ 0 on [0,R]} (possibly ∞).

## 3. Theorem A: F is one-to-one on the open disc B(R*) and on no larger centred disc
*H is positive semidefinite on B(R*).* The zeros of h lie among the roots of R'²−36r²Q², L²−4r²Q² and (R'−L)(9L−R')−64r²Q². The first two equal 1 at r=0. The third vanishes identically only if all coefficients vanish (comparing the lowest-order terms gives k1=4Q² and k2=−3k1²/8; the leading terms then force k3=0, k2=0, k1=0, Q=0), and then F is the identity and h=1. So h has finitely many zeros. H(0)=I. Moving outward along a ray, an eigenvalue of H can become negative while det H ≥ 0 only if both eigenvalues vanish together at some x, i.e. H(x)=0. Then rb=0 and L+2ra=0, R'+6ra=0.
 - If Q>0, b=0 gives a=±Q. Replace a by a∓ε (0<ε small) on the same circle: D = (∓6rε)(∓2rε) − 4r²(2Qε−ε²) = 16r²ε² − 8r²Qε < 0, contradicting h≥0.
 - If Q=0, then R'=L=0. But on [0,r) all points have h=R'L≥0 with L(0)=1. Take the first zero of L, at r₁≤r. On (0,r₁) L>0, hence R'≥0, so ρL(ρ²) is nondecreasing and positive there, and cannot reach 0 at r₁. Contradiction.
So both eigenvalues stay ≥0 on B(R*). Hence the diagonal entry L+2ra ≥0 for all a, i.e. L ≥ 2rQ ≥ 0, and likewise R' ≥ 6rQ ≥ 0. So R'+3L≥0, and a₀>Q cannot occur.

*One-to-one.* H is singular only on the finitely many circles where h=0. For distinct x,z in B(R*), the function τ ↦ Φ(x+τ(z−x)) has second derivative ≥0, vanishing at finitely many τ (a line meets a circle at most twice). So its derivative is strictly increasing, and (F(z)−F(x))·(z−x)>0. Thus F(z)≠F(x), and Φ is strictly convex on B(R*).

*Maximal.* If R*<∞, any larger disc B contains a point with det DF<0, and det DF(0)=1. A continuous one-to-one map of the connected open set B into R² is a homeomorphism onto its image (invariance of domain) and has constant local degree +1 or −1. Where det DF≠0 the local degree is its sign. Both signs occur, a contradiction. ∎

**Barrel case.** If R' ≤ L on [0,R*], the interior expression [(R'−L)(9L−R')−64r²Q²]/16 is ≤0 whenever R'≥0. If Q>0 it is <0 at r>0, so on (0,R*) h is given by (R'−6rQ)(L−2rQ). Put p=R'−6rQ. Since R'≤L, p≥0 gives L−2rQ ≥ 4rQ > 0. Also the vertex condition a₀≤−Q reads R'+3L ≥16rQ, and p≥0 gives R'+3L ≥ 4R' ≥ 24rQ. So where p≥0, h has the sign of p, and just past a sign change of p, h<0. Hence R* is the first sign change of p(r)=1−6Qr+3k1r²+5k2r⁴+7k3r⁶, and the fold starts at x=−r q/Q. For Q=0 it is the first sign change of R', the known radial result.

In general R* is the smallest root of R'−6rQ, L−2rQ (where R'+3L ≥16rQ) or (R'−L)(9L−R')−64r²Q² (where R'+3L<16rQ) at which h changes sign.

## 4. Theorem B: k2=k3=0
F is a bijection of R² iff k1 ≥ 3Q². Otherwise R* = 1/(3Q+sqrt(9Q²−3k1)).

Here R'=1+3k1s, L=1+k1s, p=1−6Qr+3k1s, and 3(L−2rQ)=p+2.
*Interior branch excluded while p≥0 and 3rQ≤1.* It needs R'+3L=4+6k1s<16rQ. But p≥0 gives 6k1s ≥12rQ−2, so 2+12rQ<16rQ, i.e. rQ>1/2, contradicting rQ≤1/3.

*k1<3Q² (or Q=0, k1<0).* The first root of p is r₁=1/(3Q+sqrt(9Q²−3k1)), a simple root with r₁<1/(3Q) if Q>0. On [0,r₁] p≥0, so h=p(p+2)/3≥0. Just past r₁, p<0 and D(r,−Q)=p(p+2)/3<0. So R*=r₁ and F is not one-to-one on the plane.

*k1≥3Q².* p ≥ 1−6Qr+9Q²r²=(1−3Qr)²≥0 for all r, so p(p+2)/3≥0. Interior branch: 4+6k1s−16Qr ≥ 4+18(Qr)²−16Qr, whose discriminant 256−288<0, so it never applies. So h≥0 everywhere, R*=∞ and F is one-to-one. Onto: F(x)·x = s(L+3q·x) ≥ s(1+3Q²s−3Qr) ≥ s/4, so |F(x)|≥r/4 and F is proper. Its image is closed, and open by invariance of domain, hence all of R². ∎

## 5. Undistortion as convex minimization
Fix ρ<R* small enough that H is positive definite on the closed disc B̄(ρ) (any ρ below the first zero of h). Let m>0 be the minimum and M the maximum eigenvalue of H there. For any y, f(x)=Φ(x)−y·x is strongly convex on B̄(ρ), with a unique minimizer x*.
- If y∈F(B̄(ρ)), the point with F(x)=y has ∇f=0, so it is x*.
- If ∇f(x*)=F(x*)−y≠0, then y∉F(B̄(ρ)): no preimage exists in the disc.

*Rate.* Let x⁺ be the projection of x−∇f(x)/M onto B̄(ρ). It minimizes f(x)+∇f(x)·(z−x)+(M/2)|z−x|² over z in the disc, and this bounds f(z) from above. Take z=x+θ(x*−x), θ=m/M, d=|x*−x|. Strong convexity gives ∇f(x)·(x*−x) ≤ f(x*)−f(x)−(m/2)d². Hence f(x⁺) ≤ f(x) − θ(f(x)−f(x*)) − θ(m/2)d² + (M/2)θ²d², and the last two terms cancel:
f(x⁺)−f(x*) ≤ (1−m/M)(f(x)−f(x*)).
Any step that does at least as well as x⁺ (for example the better of x⁺ and a Newton step) keeps this rate from every starting point.

*Choosing ρ when R*=∞.* If ρ(L(ρ)−3Qρ)>|y|, then on |x|=ρ, F(x)·x ≥ ρ²(L−3Qρ) > |y|ρ ≥ y·x. So f increases outward on the circle, and the minimizer is interior with F(x*)=y.

## 6. OpenCV's iteration
It repeats G(x)=(y−2(q·x)x−s q)/L(x). At a solution F(x)=y, differentiating L G = y − T(x), T=2(q·x)x+s q, gives L·DG + x∇Lᵀ = −DT. Since DF = L I + x∇Lᵀ + DT, DG = I − DF/L. DF is symmetric, so DG has real eigenvalues 1−λ/L. In B(R*), λ≥0 and L>0. So some eigenvalue exceeds 1 in absolute value iff λ_max(DF) > 2L: the solution is then linearly unstable. If 0<λ and λ_max<2L, the iteration converges locally. For p1=p2=0 the condition is R'>2L. Example: k1=0.5, r=3 gives 14.5 > 11, although that map is a bijection of the plane. ∎

## Repairs after refereeing (Section 5)
1. Uniqueness, the "no preimage" certificate and the interior-minimizer condition need only the strict convexity of Φ (Theorem A), so they hold on B̄(ρ) for every finite ρ ≤ R*, also when H is singular on a circle inside. Positive definiteness (m > 0) is needed only for the linear rate. To cover the whole disc in the claim, minimize over B̄(R*).
2. If R* = ∞, then ρ(L(ρ) − 3Qρ) → ∞, so a suitable ρ exists for every y. Here L ≥ 0 everywhere, so if k3 ≠ 0 then k3 > 0 and the expression grows like k3ρ⁷; if k3 = 0 ≠ k2 then k2 > 0 and it grows like k2ρ⁵; if k2 = k3 = 0 then k1 ≥ 3Q² (Theorem B) and it is at least ρ/4.
