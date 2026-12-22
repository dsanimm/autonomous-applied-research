# Proof (continuous frequency search): the closed formula is not an upper bound, whatever the frequency range

## Setting

Observing times t_1..t_N, equal weights, noise x_i independent N(0,1) (known variance). Model at frequency f:
constant + cos(2πft) + sin(2πft) (floating mean, Astropy's default). With 1 the all-ones vector, let V_f be the part of
span{1, cos(2πft), sin(2πft)} orthogonal to 1, P_f the orthogonal projection onto it, and z(f) = |P_f x|²/2.
Let T = max t − min t, D = mean(t²) − mean(t)², and

    W = fmax √(4πD),   DAV(z) = e^{-z}(1 + W√z),   BAL(z) = 1 − (1 − e^{-z}) exp(−W√z e^{-z}).

DAV and BAL are Astropy's `davies` and `baluev` expressions in `psd` normalisation. Since 1 − e^{-a} ≤ a,
BAL = e^{-z} + (1 − e^{-z})(1 − exp(−W√z e^{-z})) ≤ DAV. So whatever exceeds DAV exceeds BAL.
Write FAP(z) = P( max_{0<f≤fmax} z(f) > z ) and

    Q3(z) = P(χ²_3 > 2z) = erfc(√z) + 2√(z/π) e^{-z}.

**The design.** N ≥ 4, n = N − 1, 0 < ε < 1: times t_i = ε y_i, y_i = (i−1)/(n−1), i = 1..n, and one time t_N = 1.
So T = 1 and frequencies are in units of 1/T. (Only "n ≥ 3 distinct y_i in [0,1], one of them 0" is used.)

## Theorem 1 (false-alarm probability)

Let fmax = m/T with any fixed m > 1. For every z > 0,

    liminf_{ε→0} FAP(z) ≥ ½ Q3(z) + ½ e^{-z},
    lim_{ε→0} DAV(z) = e^{-z}(1 + W_N √z),   W_N = m √(4π(N−1)) / N.

Hence the limiting ratio FAP/DAV is at least

    [ ½ + ½ e^z Q3(z) ] / [ 1 + W_N √z ],                                             (1)

where e^z Q3(z) = e^z erfc(√z) + 2√(z/π) > 1. For fixed m and z, W_N → 0 as N → ∞, so (1) tends to
½ + ½ e^z Q3(z) > 1, which grows like √(z/π). Thus for **every** m > 1 and z > 0 there are N equally weighted times
for which both closed expressions are smaller than the true false-alarm probability.

### Proof

*Closed side.* As ε → 0 the times tend to n zeros and a one, so D → (1/N) − (1/N)² = (N−1)/N².

*Step 1, limiting subspaces.* Fix a real s and take f = 1 + εs, which lies in (0, m] for small ε. Modulo 2π the phase
2πft is 2πε(1+εs)y_i at the first n points and 2πεs at the last. So the phase vector is ψ = 2πε(u + O(ε)) with
u = (y_1, …, y_n, s). Therefore

    sin ψ /(2πε) → u,     (1 − cos ψ)/(½(2πε)²) → u²  (entrywise square).

The vectors 1, u, u² are linearly independent, because u has at least three distinct entries. So
span{1, cos ψ, sin ψ} = span{1, sin ψ/(2πε), (1−cos ψ)/(½(2πε)²)} converges to span{1,u,u²}, and P_f converges to
the projection onto V(s) = span{1,u,u²} ⊖ 1. This is a plane.

*Step 2, all V(s) lie in one 3-space.* Let E be the set of vectors (q(y_1), …, q(y_n), c), q a real polynomial of degree
≤ 2, c real. Since n ≥ 3, dim E = 4, and 1 ∈ E. Put E' = E ⊖ 1, dim E' = 3. A vector (q;c) of E lies in
span{1,u,u²} exactly when c = q(s).
Let φ_1, φ_2 be the polynomials of degree 1, 2 with positive leading coefficients, with 1 orthogonal under
⟨p,q⟩ = Σ_{i≤n} p(y_i)q(y_i) and normalised. Then e_1 = (φ_1;0), e_2 = (φ_2;0) and
b = √(n/N) (−1/n, …, −1/n, 1) form an orthonormal basis of E' (|b|² = (n/N)(1/n + 1) = 1, b·1 = 0).
The vector x_1e_1 + x_2e_2 + x_3b has q = x_1φ_1 + x_2φ_2 − x_3√(n/N)/n and c = x_3√(n/N), so it lies in V(s) iff

    x_1 φ_1(s) + x_2 φ_2(s) = x_3 √(N/n).                                              (2)

*Step 3, when some V(s) contains the whole of x's E' part.* Let x_1,x_2,x_3 be the coordinates of the projection of the
noise x onto E'; they are independent N(0,1). Suppose x_2 and x_3 have the same strict sign, say positive (else change
the sign of all three). φ_2 has two real simple zeros a < a', and the zero of φ_1 lies strictly between them (interlacing
of orthogonal polynomials for a measure with at least three support points). So φ_1(a) < 0 < φ_1(a'), and at one of
a, a' the left side of (2) equals x_1φ_1 ≤ 0 < x_3√(N/n). As s → ∞ the left side → +∞. By continuity (2) has a real
solution s*. Then |P_{V(s*)}x|² = x_1² + x_2² + x_3².

*Step 4, the other signs.* As s → ∞, dividing (2) by φ_2(s) shows that the unit normal of V(s) in E' tends to e_2, so
|P_{V(s)}x|² → x_1² + x_3².

*Step 5, conclusion.* For each fixed s, Step 1 gives liminf_{ε→0} max_f |P_f x|² ≥ |P_{V(s)}x|². Hence, for almost every x,

    liminf_{ε→0} max_f |P_f x|² ≥ x_1²+x_2²+x_3²  if x_2x_3 > 0,    ≥ x_1²+x_3²  if x_2x_3 < 0.

By Fatou's lemma applied to the indicators of {max_f |P_f x|² > 2z}, liminf FAP(z) is at least
P(x_2x_3>0, x_1²+x_2²+x_3² > 2z) + P(x_2x_3<0, x_1²+x_3² > 2z). Signs and absolute values of independent normals are
independent, so this equals ½P(χ²_3 > 2z) + ½P(χ²_2 > 2z) = ½Q3(z) + ½e^{-z}.

*Step 6, e^zQ3(z) > 1.* Q3(z) = P(χ²_3 > 2z) > P(χ²_2 > 2z) = e^{-z}. The large-z growth is read off
e^z Q3 = e^z erfc(√z) + 2√(z/π). Dividing by the closed side gives (1). ∎

*Unknown variance (Astropy's default `standard` normalisation).* The statistic is Z = |P_f x|²/|x − mean|². Steps 1–4 are
unchanged and give liminf P(max Z > ζ) ≥ ½P(B_{3/2,(N−4)/2} > ζ) + ½P(B_{1,(N−3)/2} > ζ), B Beta variables, N ≥ 5
(directions, signs and norm of a normal vector are independent). For fixed ζ and N the closed expressions tend to
(1−ζ)^{(N−3)/2} + W_N × (a finite factor). With ζ = 2z/N, N → ∞, everything tends to the known-variance values, so the same
conclusion holds.

## Theorem 2 (the exact upper limit)

Davies' inequality, which Baluev uses, is FAP(z) ≤ e^{-z} + X√z e^{-z}, where X = X(fmax) is the exact factor that the closed
formula replaces by W. X is an integral over frequency, hence additive over disjoint intervals. For the design above, integer
M ≥ 1 and fmax = m/T, m > M,

    liminf_{ε→0} X ≥ M/√π,   so   liminf X/W ≥ (M/m) · N / (2π√(N−1)).                 (3)

*Proof.* Fix k ∈ {1..M} and a small η > 0. Put f = k + εks. Modulo 2π the last phase is 2πεks and the cluster phases are
2πεk(1+εs)y_i, so the phase vector is ψ = 2πkε(u + O(ε)) and the proof of Theorem 1 applies word for word. It uses only frequencies in
I_k = (k−η, k+η) once ε is small. Davies' inequality on I_k alone, with factor X_k, gives
e^{-z}(1 + √z liminf X_k) ≥ ½Q3(z) + ½e^{-z}, that is liminf X_k ≥ ½(e^zQ3(z) − 1)/√z for every z. Let z → ∞:
the right side tends to 1/√π. The I_k are disjoint, so X ≥ ΣX_k. Divide by W → m√(4π(N−1))/N. ∎

(The regularity Davies needs holds: for ε small the three vectors are independent for all f in I_k — the N ≥ 4 phases contain
three distinct values mod 2π — so P_f is real-analytic in f.)

So X/W is unbounded over designs, growing at least like √N/(2π)·(M/m) for equal weights, at every fixed m > 1. It does not
die out as m grows. The ratio of the full limits is (1+X√z)/(1+W√z), which tends to X/W as z → ∞ at a fixed design; at a fixed z
(3) alone says nothing about its growth.

## Remark: no constant in the model (sketch, not part of the claim)

For the two-parameter model (cos and sin only) the same argument near f = k/2 gives limit planes span{1,u}, up to a sign change of
the last coordinate, inside the 3-space of vectors (p;c), deg p ≤ 1. Membership is p(s) = ±c, linear in s, hence solvable for almost
every x. So liminf FAP ≥ Q3(z) for every m > ½, twice the leading term of Theorem 1.
