> **What this is.** The report of Gemini Neon, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee Report: Five-Coefficient Lens Distortion as a Gradient Map

Target folder: `` (`claim.md`, `proof.md`, `verify.py`).

## Summary of Verdicts

| # | Item | Verdict |
|---|---|---|
| 1 | OpenCV vector form & gradient / Hessian structure | **PROVED** |
| 2 | Minimum determinant on a circle (3 cases) & finitely many zeros of $h$ | **PROVED** |
| 3 | Theorem A (PSD inside, simultaneous vanishing, injective on open disc, maximal, barrel case) | **PROVED** |
| 4 | Theorem B (both directions, $k_1=3Q^2$, $Q=0$, $k_1<0$, surjectivity) | **PROVED** |
| 5 | Convex minimization (uniqueness, non-existence, rate, choosing $\rho$ when $R^*=\infty$) | **GAP you can fix** |
| 6 | OpenCV fixed-point instability ($\lambda_{\max} > 2L$, failure inside disc, $k_1=0.5, r=3$) | **PROVED** |
| 7 | `claim.md` sentence-by-sentence audit & numerical reproducibility | **GAP you can fix** (minor wording on Claim 3; missing `.npz` data noted, not counted as a math gap) |
| 8 | Earlier work up to December 2026 & comparison with Leotta et al. (2022) and `deltacamera` | **PROVED** (no prior statement of the gradient structure, exact $R^*$ with $p_1,p_2$, or $k_1 \ge 3(p_1^2+p_2^2)$ found) |

---

## Detailed Point-by-Point Assessment

### 1. Vector form against OpenCV's formula and gradient claim — **PROVED**
- **OpenCV formula match.** OpenCV's documented 5-coefficient model (`k1, k2, p1, p2, k3`) in normalized coordinates is
  $$x' = x L + 2p_1 xy + p_2(r^2 + 2x^2), \qquad y' = y L + p_1(r^2 + 2y^2) + 2p_2 xy,$$
  with $r^2 = x^2+y^2$, $L = g(r^2) = 1+k_1 r^2+k_2 r^4+k_3 r^6$. Setting $q = (p_2, p_1)$ (note $p_2$ first, $p_1$ second, both `+`), $F(x) = g(s)x + 2(q\cdot x)x + s q$ expands componentwise to the exact OpenCV formula. Verified numerically against both the literal formula (`max diff = 1.78e-15`) and installed `cv2.projectPoints` (`4.44e-15`).
- **Gradient and Hessian.** For $\Phi(x) = \frac{1}{2}\int_0^s g(t)\,dt + (q\cdot x)s$, $\nabla s = 2x$ gives $\nabla\Phi(x) = g(s)x + s q + 2(q\cdot x)x = F(x)$, and $DF = H = (L+2q\cdot x)I + 2g'(s)xx^T + 2(xq^T+qx^T)$, which is symmetric for any $C^1$ radial factor $g$. Verified via central finite differences (`1.57e-8`) and `verify.py`'s complex-step check (`1.6e-15`). Thin-prism terms ($s_1, s_3$) break symmetry as claimed (`|J01 - J10| = 0.014` for $s_1=0.01$).

### 2. Least determinant on a circle, all three cases, and finitely many zeros of $h$ — **PROVED**
- **Determinant formula.** Writing $x = r u$ ($r>0$), $q = a u + b u^\perp$ ($a^2+b^2=Q^2$), $H$ in basis $(u, u^\perp)$ is $\begin{pmatrix} R'+6ra & 2rb \\ 2rb & L+2ra \end{pmatrix}$ with $R' = L + 2sg'(s)$, giving $D(r,a) = 16r^2 a^2 + 2r(R'+3L)a + R'L - 4r^2 Q^2$.
- **Three cases.** Since $16r^2 > 0$, $D(r,a)$ is strictly convex in $a$ with vertex $a_0 = -(R'+3L)/(16r)$:
  - $-Q \le a_0 \le Q$: $h = R'L - 4r^2 Q^2 - (R'+3L)^2/16 = [(R'-L)(9L-R') - 64r^2 Q^2]/16$.
  - $a_0 < -Q$: $h = D(r,-Q) = (R'-6rQ)(L-2rQ)$.
  - $a_0 > Q$: $h = D(r,Q) = (R'+6rQ)(L+2rQ)$.
  All three agree when $Q=0$ (giving $R'L$). Numerically verified against a 720-angle circle grid over 200 random parameter sets hitting all three branches (`[113, 23, 64]`, max relative error `1.02e-5` from angular discretization).
- **Finitely many zeros of $h$.** Both $R'^2-36r^2Q^2$ and $L^2-4r^2Q^2$ equal $1$ at $r=0$, so neither vanishes identically. The interior polynomial equals $4s[(k_1+2k_2 s+3k_3 s^2)(4+3k_1 s+2k_2 s^2+k_3 s^3) - 16Q^2]$; its leading terms ($3k_3^2 s^5$, then $4k_2^2 s^3$, then $3k_1^2 s$) force $k_3=k_2=k_1=0$, and the $s^0$ term then forces $Q=0$, in which case $F=\mathrm{id}$ and $h\equiv 1$. Hence $h$ has finitely many zeros.

### 3. Theorem A — **PROVED**
- **PSD on $B(R^*)$ and simultaneous vanishing.** Along any ray $t \mapsto tu$ ($t \in [0, R^*)$), eigenvalues $\lambda_1(t)\le\lambda_2(t)$ vary continuously from $(1,1)$ with $\lambda_1\lambda_2 = \det H \ge h \ge 0$. At $t_0 = \inf\{t : \lambda_1(t) < 0\}$, continuity forces $\lambda_1(t_0) = 0$ and $\lambda_2(t_0) \le 0$, hence $H(t_0 u) = 0$.
  - For $Q>0$: $H=0 \implies b=0, a=\pm Q$; perturbing $a \mapsto a\mp\epsilon$ gives $D = 16r^2\epsilon^2 - 8r^2 Q\epsilon < 0$ for $0 < \epsilon < Q/2$, contradicting $h \ge 0$.
  - For $Q=0$: $L(r)=0$ with $h=R'L \ge 0$ on $[0,r)$ and $L(0)=1$ is impossible because up to the first zero $r_1 \le r$ of $L$, $L>0 \implies R'\ge 0 \implies \rho L(\rho^2)$ is positive and nondecreasing on $(0,r_1)$, so $r_1 L(r_1^2) > 0$.
  Thus $H \succeq 0$ on $B(R^*)$, giving $L \ge 2rQ \ge 0$, $R' \ge 6rQ \ge 0$, and $R'+3L \ge 0$, so $a_0 > Q$ never occurs on $[0, R^*]$. *(Minor exposition note: the $Q=0$ subcase actually establishes $L>0$ on $B(R^*)$, which is used later in Section 6.)*
- **One-to-one on open $B(R^*)$.** For $x \neq z \in B(R^*)$, $\psi(\tau) = \Phi(x+\tau(z-x))$ has $\psi''(\tau) = (z-x)^T H (z-x) \ge 0$, vanishing only when $H$ is singular, i.e., when $|x+\tau(z-x)|$ hits one of the finitely many zeros of $h$ (at most twice per circle). Hence $\psi'$ is strictly increasing, $(F(z)-F(x))\cdot(z-x) > 0$, $F$ is injective on $B(R^*)$, and $\Phi$ is strictly convex there.
- **No larger centred disc.** If $R^* < \infty$, any disc $B(R)$ with $R > R^*$ contains both $0$ ($\det DF = 1 > 0$) and a point with $\det DF < 0$. Injectivity on connected open $B(R)$ implies a homeomorphism onto an open image (invariance of domain) with constant local degree $\pm 1$, contradicting opposite signs of $\det DF$.
- **Barrel case ($R' \le L$ on $[0, R^*]$).** Whenever $0 \le R' \le L$, $(R'-L)(9L-R')-64r^2Q^2 \le 0$ ($<0$ for $Q>0, r>0$), so $h = p(L-2rQ)$ with $p=R'-6rQ$. Moreover $p \ge 0 \implies L-2rQ \ge 4rQ > 0$ and $R'+3L \ge 24rQ > 16rQ$ (strictly in $a_0 < -Q$). By continuity across $R^*$, $R^*$ is the first sign change of $p$ (and for $Q=0$, $L(R^*) > 0$ by monotonicity of $\rho L(\rho^2)$, so $R^*$ is the first sign change of $R'$).
- *(Implementation note on `verify.py`)*: `verify.py`'s `Rstar()` returns the first *zero* of $h$ rather than the first *sign change* (its docstring acknowledges this), so on a touching-zero case like $k_1=3Q^2, Q=0.2$ it returns `1.666667` instead of `inf`. The mathematics in `proof.md` correctly specifies sign change.

### 4. Theorem B ($k_2 = k_3 = 0$) — **PROVED**
- **Interior branch exclusion.** $R'+3L = 4+6k_1 s < 16rQ$ combined with $p = 1-6Qr+3k_1 s \ge 0$ forces $2+12rQ < 16rQ \implies rQ > 1/2$, impossible for $3rQ \le 1$.
- **$k_1 < 3Q^2$ (including $k_1 < 0$, $k_1 = 0$ with $Q > 0$, and $Q = 0, k_1 < 0$).** The rationalized root $r_1 = 1/(3Q+\sqrt{9Q^2-3k_1})$ is always the smallest positive root of $p$, is simple (since $9Q^2-3k_1 > 0$), and satisfies $3r_1 Q < 1$ when $Q>0$ (and $0 \le 1$ when $Q=0$). On $[0,r_1]$, $h = p(p+2)/3 \ge 0$; just past $r_1$, $p < 0$ and $p+2 > 0$, so $h \le D(r,-Q) < 0$. Hence $R^* = r_1 < \infty$ and $F$ is not globally injective.
- **$k_1 \ge 3Q^2$ (including borderline $k_1 = 3Q^2$ and $Q = 0, k_1 \ge 0$).** $p \ge (1-3Qr)^2 \ge 0$, and $4+6k_1 s - 16Qr \ge 18(Qr)^2 - 16Qr + 4 > 0$ (discriminant $256-288 = -32 < 0$), so $a_0 < -Q$ everywhere and $h = p(p+2)/3 \ge 0$ on $[0,\infty)$. Hence $R^* = \infty$ and $F$ is globally injective (even at $k_1 = 3Q^2$, where $h$ touches $0$ on the single circle $r=1/(3Q)$).
- **Onto.** $F(x)\cdot x = s(L+3q\cdot x) \ge s(1+3Q^2s-3Qr) = s(3(Qr-\frac{1}{2})^2 + \frac{1}{4}) \ge s/4 \implies |F(x)| \ge r/4$. Thus $F$ is proper (closed image) and open by invariance of domain, so $F(\mathbb{R}^2) = \mathbb{R}^2$.

### 5. Convex minimization — **GAP you can fix**
- **What is correct.** Whenever $m I \preceq H \preceq M I$ ($m > 0$) on $\overline{B}(\rho)$, $f(x)=\Phi(x)-y\cdot x$ is $m$-strongly convex and $M$-smooth, yielding a unique minimizer $x^*$, the non-existence certificate ($\nabla f(x^*) \neq 0 \implies y \notin F(\overline{B}(\rho))$), and the projected-gradient linear rate $f(x^+)-f(x^*) \le (1-m/M)(f(x)-f(x^*))$ (every step of the algebra is exact). For $R^*=\infty$, $\rho(L(\rho)-3Q\rho) > |y|$ implies $\nabla f(x)\cdot x > 0$ on $|x|=\rho$, forcing an interior minimizer with $F(x^*)=y$.
- **Gaps and fixes:**
  1. **Touching-zero conflict with $H \succ 0$ when $R^* = \infty$ (or $r_0 < R^*$).** Section 5 requires $\rho$ below the first zero $r_0$ of $h$ so that $m > 0$. However, when $h$ has a non-sign-changing zero $r_0 < R^*$ — for example Theorem B's borderline $k_1 = 3Q^2, k_2 = k_3 = 0, Q > 0$ where $r_0 = 1/(3Q)$ and $R^* = \infty$ — choosing $\rho$ with $\rho(L(\rho)-3Q\rho) > |y|$ for large $|y|$ forces $\rho > r_0$ (e.g., $Q=0.2, x^*=(-3, 0.5)$ gives $\rho = 3.815 > r_0 = 1.667$), where $m = 0$ on $\overline{B}(\rho)$ so the linear rate $(1-m/M)$ does not apply.
     - **Fix:** State that *uniqueness*, the *non-existence certificate*, and the *interior-minimizer condition* hold on $\overline{B}(\rho)$ for every finite $\rho \le R^*$ by strict convexity of $\Phi$ (Theorem A), without requiring $m > 0$; restrict the linear rate $(1-m/M)$ to $\rho < r_0$, noting that for $r_0 \le \rho \le R^*$ projected gradient still converges to $x^*$ at $O(1/k)$ rate by convexity and $M$-smoothness.
  2. **Existence of $\rho$ when $R^* = \infty$ is unproved.** `proof.md` assumes a $\rho$ satisfying $\rho(L(\rho)-3Q\rho) > |y|$ exists whenever $R^* = \infty$, without proving $\rho(L(\rho)-3Q\rho) \to \infty$.
     - **Fix:** Add a 2-line degree check for the 5-coefficient model: since $R^*=\infty \implies L(\rho) \ge 0$ for all $\rho$, if $k_3 \neq 0$ then $k_3 > 0$ and $\rho(L-3Q\rho) \sim k_3\rho^7 \to \infty$; if $k_3=0, k_2 \neq 0$ then $k_2 > 0$ and $\sim k_2\rho^5 \to \infty$; if $k_3=k_2=0$ then $k_1 \ge 3Q^2$ (Theorem B) and $\rho(L-3Q\rho) \ge \rho/4 \to \infty$.
  3. **Sub-disc vs full disc.** Minimizing over $\overline{B}(\rho)$ with $\rho < R^*$ certifies non-existence only in $\overline{B}(\rho)$, not in the annulus $\rho < |x| < R^*$.
     - **Fix:** Either qualify as "in $\overline{B}(\rho)$" or minimize over $\overline{B}(R^*)$ (where $\Phi$ remains strictly convex, at the cost of $m=0$).

### 6. OpenCV's fixed-point iteration instability — **PROVED**
- **Derivative and eigenvalues.** OpenCV's `undistortPoints` iterates $G(x) = (y - T(x))/L(x)$ with $T(x) = 2(q\cdot x)x + s q$. Differentiating $L G = y - T$ at a fixed point $F(x^*) = y$ gives $DG(x^*) = I - DF(x^*)/L(x^*)$ (verified against finite differences on random $k, q$: max error `7.00e-10`). Since $DF$ is symmetric with eigenvalues $\lambda_i \ge 0$ and $L > 0$ on $B(R^*)$ (see Section 3 note for $Q=0$), $DG$ has real eigenvalues $1 - \lambda_i/L \le 1$, so $\max_i |1 - \lambda_i/L| > 1 \iff \lambda_{\max}(DF) > 2L$.
- **Failure inside $B(R^*)$ and example $k_1 = 0.5, r = 3$.** With $k_1=0.5, k_2=k_3=p_1=p_2=0$, $R^*=\infty$ (bijection of $\mathbb{R}^2$), yet at $r=3$: $L = 5.5$, $2L = 11$, $R' = 14.5 > 11$, giving $DG$ eigenvalues $\{-18/11 \approx -1.636364, 0\}$. Iterating $G$ from $x^* + (10^{-6}, 0)$ diverges to $|x - x^*| = 0.215$ after 25 iterations.

### 7. Sentence-by-sentence audit of `claim.md` & reproducibility — **GAP you can fix**
- **Title, Claim intro, Claims 1, 2, 4, Limits (thin-prism/tilt), Closest work:** All mathematically accurate and consistent with `proof.md`.
- **Claim 3 ("Inside that disc, undistortion is a strictly convex minimization. It returns the unique answer or proves none exists there."):** Minor precision gap — as noted in Point 5, minimizing on a strict sub-disc $\overline{B}(\rho)$ ($\rho < R^*$) certifies non-existence on $\overline{B}(\rho)$ rather than all of $B(R^*)$, unless one minimizes over $\overline{B}(R^*)$ (losing strong convexity) or qualifies "there" as $\overline{B}(\rho)$.
- **Numerical reproducibility:**
  - **Not reproducible (missing files, not counted as a math gap):** `src/dna_rendering.npz` and `src/jrdb.npz` are not supplied in this folder, so `verify.py data` fails with `FileNotFoundError`. Consequently, the 28-camera aggregate, the two DNA-Rendering failure rates (`9.6%` and `0.9%`), and the `< 0.5%` tangential shift / Newton success across all 28 cameras cannot be independently verified from the supplied files.
  - **Reproduced from supplied code:**
    - `kornia #3273`: $R^* = 1.541161$ (radial-only $1.544475$, shift $0.215\%$), $\max_{|x|=R^*} |F(x)| = 1.028720 < \min |y_{\text{corner}}| = 1.148217$ (for `[0,3839] x [0,2159]`) and $1.148927$ (for `[0,3840] x [0,2160]`). All four corners indeed have no preimage in $B(R^*)$. *(Minor bug in `verify.py` line 137: corners are written `[0,0],[0,2159],[3840,0],[3839,2160.]`, mixing `3839/3840` and `2159/2160`; both conventions give the same conclusion.)*
    - All 7 hardcoded held-out calibrations (`H36M-54138969`, `H36M-55011271`, `TUM-fr1`, `TUM-fr2`, `USGS-c2`, `CMU-c0`, `OpenCV-left`): tangential shift in $R^*$ is `0.000%` to `0.001%` (all `< 0.5%`).

### 8. Earlier work (up to December 2026) — **PROVED**
- **Photogrammetry (Conrady 1919; Brown 1966, 1971):** Conrady derived decentering distortion from misaligned-lens coma; Brown formulated the modern $(p_1, p_2)$ model and showed projective equivalence to thin-prism tilt. While transverse ray aberrations in Seidel wave-aberration theory are gradients of a scalar wave-aberration potential $W$ (with coma $\propto (q\cdot x)r^2$ in pupil coordinates), no photogrammetry or computer-vision source was found noting that the 5-coefficient Brown-Conrady image-plane map is a gradient field with symmetric Jacobian or using this for invertibility/convex undistortion.
- **Invertibility papers & libraries:**
  - **Leotta, Russell & Matrai (WACV 2022),** *"On the Maximum Radius of Polynomial Lens Distortion"*: solves $R'=0$ for radial-only polynomials and omits $p_1, p_2$ — matches `claim.md`.
  - **`deltacamera` (Sárándi):** verified directly from `docs/explanation/distortion-validity.rst` on GitHub — locates $\det J = 0$ numerically along 24 coarse rays refined to 128 rays via Newton's method; makes no mention of gradient structure, symmetric Jacobian, Hessian, potential, or convexity — matches `claim.md`.
  - **Recent / related works checked (web + DataCite through Dec 2026):** `arXiv:1804.03584` (*Geometrical analysis of polynomial lens distortion models*, 2018); `10.5281/zenodo.25467028` (*Formal Guarantees for Adaptive Optical Compensation*, 2026 — addresses conditional invertibility and out-of-domain Newton roots for radial-tangential models without gradient/Hessian structure or $k_1 \ge 3(p_1^2+p_2^2)$); OpenCV & Kornia (`#3273`) issues (report empirical fixed-point divergence without the $\lambda_{\max} > 2L$ spectral criterion).
- **Bare mathematics:** Gradient/symmetric-Jacobian polynomial maps appear in the Jacobian Conjecture literature (e.g., de Bondt & van den Essen symmetric/cubic reductions; Pinchuk's real counterexample) and Monge-Ampère / optimal transport (Brenier's theorem), providing general background, but no prior source was found giving the exact $R^*$ formula or $k_1 \ge 3(p_1^2+p_2^2)$ criterion for the Brown-Conrady map.

---

## What Was Run
1. `python verify.py theory` — all 4 theory checks passed (`33s`, 1 thread).
2. Independent verification script `out/referee_verify.py` (1 thread, numpy + installed `cv2`, plus read-only metadata fetches from `api.datacite.org` and GitHub for `deltacamera` and `kornia #3273`) verifying: OpenCV literal & `cv2.projectPoints` agreement, finite-difference gradient, thin-prism asymmetry, all 3 branches of $h(r)$ against brute-force circle grids, touching-zero borderline $k_1=3Q^2$ ($m=0$ on chosen $\overline{B}(\rho)$), $Q=0$ & $k_1 \le 0$ cases, $DG = I - DF/L$ and divergence at $k_1=0.5, r=3$, `kornia #3273` corners, and the 7 hardcoded held-out calibrations.
