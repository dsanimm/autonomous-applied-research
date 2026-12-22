> **What this is.** The report of Gemini Helium, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee Report: `proof_s16y`

**Verdict summary.** The main mathematical theorem is **true and essentially proved**, with two minor, easily fixable gaps in the write-up (clamping `max(1, Ef - σr)` in the quantile step of (a); explicitly stating even `n` and adding the 2-line proof for harmonic periods in (c)) and minor wording imprecisions in `claim.md` (omitting `0 < ε < 1/2`, slightly ambiguous "average offset" phrasing for simulation results). The prior-work comparison against Lehoczky–Sha–Ding (1989) could not be closed completely because the original 1989 IEEE RTSS PDF is unavailable, though Bini & Buttazzo's (2005) restatement of their Theorem 1 uses a different model/formula (equal/independent `C_j` with `T_j ~ Uniform[1, B]`, yielding `0.8895` at `B = 100` vs. `0.7780` for equal utilizations).

Independent verification script: `audit_check.py` (written from scratch, does not import `verify.py` or `sim.py`).

---

## 1. Reduction to `f = g(V)`, Lemma 1 (half range), periods longer than `t`, ties

**Status:** **PROVED**

- **Reduction to `f = g(V)`.** For `0 < T_1 <= ... <= T_n`, synchronous release, `D_i = T_i`, RM priorities (ties broken by index), and `C_j = u V_j T_j` (`u >= 0`, `V` uniform on `{v_j >= 0, sum v_j = 1}`), the exact Joseph–Pandya / Lehoczky–Sha–Ding test is that for every `i in {1, ..., n}` there exists `t in (0, T_i]` with `sum_{j<=i} C_j ceil(t/T_j) <= t`. Dividing by `t > 0` gives `u sum_{j<=i} V_j a_j(t) <= 1` with `a_j(t) = T_j ceil(t/T_j)/t`.
- **Finite set / attainment of minimum.** Let `S_i = {T_i} U {m T_j : 1 <= j <= i, m >= 1, m T_j < T_i}`. Because `ceil(t/T_j)` is left-continuous and jumps only just after integer multiples of `T_j`, every `ceil(t/T_j)` is constant on each half-open interval `(s_{r-1}, s_r]` between consecutive points of `S_i`. Since `x_j >= 0`, `sum_{j<=i} x_j a_j(t)` is non-increasing on `(s_{r-1}, s_r]` and attains its minimum at the right endpoint `s_r`. Hence `inf_{0<t<=T_i}` is a true `min` over the finite set `S_i`, so schedulability iff `u <= λ = 1/g(V)` is exact (including boundary `u = λ`, and `u* = 1/f0 = n/g(1)` for equal utilizations).
- **Ties between equal periods.** With ties broken by index, if `T_j = T_k` with `j < k <= i`, task `j` interferes with task `k` and task `i` with `ceil(t/T_j)` jobs on `[0, t)` (at `t = T_i`, `ceil(T_i/T_j) = 1`). The exact condition holds unchanged. Moreover, since `V` is exchangeable, any deterministic tie-breaking rule induces the same law for `f = g(V)`.
- **Edge case `V_j = 0`.** Has probability 0 on the simplex. Even deterministically, for `C_i = 0`, `sum_{j<=i} C_j ceil(t/T_j) <= t` holds iff higher-priority tasks leave an idle point in `[0, T_i]` (verified at `T = [1, 2], v = [1, 0]`).
- **Lemma 1 (half range & `1 <= a_j(t) < 2`).**
  - `ceil(2y) <= 2 ceil(y)` implies `a_j(2t) <= a_j(t)`. For any `t in (0, T_i]`, picking the least integer `k >= 0` with `2^k t > T_i/2` gives `2^k t in (T_i/2, T_i]` without increasing the sum. Thus `min_{(0, T_i]} = min_{(T_i/2, T_i]}` (attained on `S_i ∩ (T_i/2, T_i]`).
  - Clearly `a_j(t) = ceil(t/T_j)/(t/T_j) >= 1`.
  - For `t in (T_i/2, T_i]` and `j <= i`: if `T_j <= t`, `y = t/T_j >= 1` gives `a_j(t) = ceil(y)/y < 1 + 1/y <= 2`; if `T_j > t` (periods strictly longer than `t`, possible up to `T_i` even when `j < i`), then `0 < t/T_j < 1`, so `ceil(t/T_j) = 1` and `a_j(t) = T_j/t <= T_i/t < 2`.
  - Consequences: taking `i = n` gives `f >= 1`; finiteness of `S_i ∩ (T_i/2, T_i]` and strict `a_j < 2` give `f < 2` (and same for `f0`). Hence `|λ - u*| = |f - f0|/(f f0) <= |f - f0|`.
- **What we ran.** In `audit_check.py`: 500 exact rational instances (including `n = 1, 2`, heavy equal-period ties, uneven period ratios up to 100, exact zero weights `v_j = 0`, explicit `T_j > t` case `T = [20, 30, 31]`). Result: `half_fail = 0`, `bounds_fail = 0`, `rta_fail = 0`, and `sim_fail = 0/136` against an independent exact event-driven preemptive RM simulator over `[0, T_n]`.

---

## 2. Lemma 2 and Part (a)

**Status:** **GAP (can fix: give the fix)** — everything through `Var(f) <= 1/n` is **PROVED**; the final quantile step has a small gap when `Ef - σr < 1`.

- **Representation.** For i.i.d. `E_j ~ Exp(1)` and `S = sum E_j`, `V = E/S` is uniform on the simplex, independent of `S ~ Gamma(n, 1)`. Since `g` is positively homogeneous of degree 1, `g(E) = S f`. `E S = n`, `E S^2 = n(n+1)`. **Proved.**
- **Lemma 2 (`Var h(X) <= E[X h'(X)^2]`).** Lipschitz `h` on `[0, ∞)` is absolutely continuous with bounded a.e. derivative `h'`. `Var h(X) <= E(h(X) - h(1))^2 <= E[|X-1| · |∫_1^X h'(y)^2 dy|]` by Cauchy–Schwarz. By Tonelli's theorem (note: proof writes "Fubini", valid by nonnegativity), the kernel is `K(y) = ∫_y^∞ (x-1)e^{-x}dx = y e^{-y}` for `y > 1` and `∫_0^y (1-x)e^{-x}dx = y e^{-y}` for `y < 1`, yielding `E[X h'(X)^2]`. This is the exact 1D weighted Poincaré (Stein-kernel) inequality for `Exp(1)`. **Proved.**
- **Efron–Stein, homogeneity, independence of `S` and `V`, and `f(2-f) <= 1`.**
  - `g` is a max-min of finitely many linear functions `L_{i,t}(x) = sum_{j<=i} x_j a_j(t)` with `0 <= a_j(t) < 2`, hence Lipschitz on `[0, ∞)^n` and `E[g(E)^2] <= 4 E[S^2] < ∞`.
  - Applying Efron–Stein `Var g(E) <= sum_j E[Var(g(E) | E_{-j})]` and Lemma 2 to each Lipschitz coordinate slice gives `Var g(E) <= E sum_j E_j (∂_j g(E))^2`.
  - Minor remark (clarifiable in 1 line): distinct pairs `(i, t) ≠ (i', t')` may give the same linear function `L_{i,t} ≡ L_{i',t'}`, which still share the same gradient `c`; the non-differentiability set is contained in the finite union `H` of *proper* homogeneous hyperplanes `{L_{i,t} = L_{i',t'} : L_{i,t} ≠ L_{i',t'}}`, which has Lebesgue measure 0 (and by Fubini, a.e. coordinate slice hits `H` in a null set). On `(0, ∞)^n \ H`, `g` coincides locally with a linear piece `L_{i,t}` (`t in (T_i/2, T_i]`), so `∂_j g = c_j in [0, 2)` (`c_j = a_j(t)` for `j <= i`, `0` for `j > i`) and `sum V_j c_j = f`.
  - Because `H` is a cone (`x in H <=> s x in H` for `s > 0`) and `g` is 1-homogeneous, `c = ∇g(E) = ∇g(V)` a.s. depends only on `V` and is independent of `S`.
  - Therefore `Var g(E) <= E[S] E[sum V_j c_j^2] = n E[sum V_j c_j^2]`. Combining with `Var g(E) = E[S^2] E[f^2] - (ES · Ef)^2 = n^2 Var f + n E[f^2]` and dividing by `n` gives `n Var f <= E[sum V_j c_j^2 - f^2]`.
  - For `c_j in [0, 2]` with weights `V_j` summing to `1` and mean `f`, `c_j(2 - c_j) >= 0` implies `sum V_j c_j^2 - f^2 <= 2f - f^2 = f(2 - f) = 1 - (f - 1)^2 <= 1`. Hence `Var f <= 1/n`. **Proved.**
- **Quantile step & range of `ε` — minor GAP.**
  - `proof.md` writes: *"f has a (1-ε)-quantile at most Ef + σr and an ε-quantile at least Ef - σr, with σ² <= 1/n, r = sqrt((1-ε)/ε). The map x -> 1/x is decreasing and 1-Lipschitz on [1,∞), so the ε- and (1-ε)-quantiles of λ differ by at most 2σr."*
  - **Gap:** `Ef - σr` can be `< 1` (even negative!) whenever `n` or `ε` is small. For example, at `Ef = 1.1`, `ε = 0.05`, `n = 10`, `Ef - 1/sqrt(ε/(1-ε) * n) = -0.278` (for `n < 1900` it is `< 1`). Thus `1/x` cannot be applied directly to `Ef - σr` on `[1, ∞)`.
  - **Range of `ε`:** `0 < ε < 1/2` is required (stated in `proof.md` Theorem (a), omitted in `claim.md`).
  - **Fix (3 lines):** Set `b = Ef + σr >= 1` and `a = max(1, Ef - σr) >= 1`, both in `[1, ∞)`. By Cantelli's inequality and `f >= 1` a.s., `P(f <= b) >= 1 - ε` and `P(f < a) <= ε` (for `σ = 0`, `f = Ef` a.s. and both hold trivially). Setting `u_lo = 1/b`, we have `P(λ >= u_lo) = P(f <= b) >= 1 - ε`.
    - If `Ef - σr >= 1`, set `u_hi = 1/a = 1/(Ef - σr)`. Then `P(λ >= u_hi) = P(f <= Ef - σr) <= ε`, and since `x -> 1/x` is 1-Lipschitz on `[1, ∞)`, `u_hi - u_lo <= b - a = 2σr`.
    - If `Ef - σr < 1`, then `b - 1 = Ef + σr - 1 < 2σr` strictly. Pick `0 < δ <= 2σr - (b - 1)` and set `u_hi = 1 + δ`. Then `P(λ >= u_hi) = 0 <= ε` (since `λ <= 1` a.s.) and `u_hi - u_lo = (1 - 1/b) + δ <= (b - 1) + δ <= 2σr <= 2 sqrt((1-ε)/(ε n))`.
    - (When `σ = 0`, `S(u) = P(λ >= u)` jumps from `1` to `0` at `u* = 1/Ef`, i.e., width `0`.)

---

## 3. Part (b)

**Status:** **PROVED**

Every step and every numerical constant was checked analytically and numerically:

- **Step 1.** `|g(E) - g(1)| <= Z := max_i sup_{T_i/2 < t <= T_i} |sum_{j<=i} ζ_j a_j(t)|`, using `|max_i min_t A_{i,t} - max_i min_t B_{i,t}| <= max_i sup_t |A_{i,t} - B_{i,t}|` and Lemma 1 (`Z` is measurable since `a_j(t)` is left-continuous in `t`). **Proved.**
- **Step 2 (splitting by ceiling & summation by parts).**
  - For fixed `i` and `t in (T_i/2, T_i]`, `J_0 = {j <= i : T_j >= t}` has `ceil(t/T_j) = 1` and `b_j = T_j/t - 1 in [0, 1)` (since `T_j <= T_i < 2t`).
  - For `k >= 1`, `J_k = {j : t/(k+1) <= T_j < t/k}` satisfies `k < t/T_j <= k+1`, so `ceil(t/T_j) = k+1` and `b_j = (k+1)T_j/t - 1 in [0, 1/k)`. Any `j in J_k` has `T_j < t <= T_i`, hence `j < i` automatically (sorted periods).
  - Because `T_j` is nondecreasing, `{J_k}_{k>=0}` are pairwise disjoint contiguous integer intervals covering `{1, ..., i}` (equal periods stay in the same `J_k`). On each `J_k`, `b_j` is nondecreasing in `j`.
  - Summation by parts: writing `b_j = b_p + sum_{m=p+1}^j (b_m - b_{m-1})` gives `sum_{j=p}^q ζ_j b_j = b_p sum_{l=p}^q ζ_l + sum_{m=p+1}^q (b_m - b_{m-1}) sum_{l=m}^q ζ_l`. Since `b_p >= 0` and `b_m - b_{m-1} >= 0`, the absolute value is at most `b_q max_{p<=m<=q} |sum_{l=m}^q ζ_l| <= β Q_k` (including `p = q`).
  - Each `Q_k` for nonempty `J_k = {p_k, ..., q_k}` equals `|P_{q_k} - P_{m_k - 1}| = |ΔP(x_k, y_k)|` with `p_k - 1 <= x_k < y_k = q_k`. For distinct nonempty intervals with `q_k < p_{k'}`, we have `y_k <= p_{k'} - 1 <= x_{k'}`, so the half-open intervals `(x_k, y_k]` are strictly disjoint subsets of `(0, n]`. **Proved.**
- **Step 3 (Hölder).** With exponents `4/3` and `4`: `Q_0 + sum_{k>=1} Q_k/k <= (1 + ζ(4/3))^{3/4} (sum_{k>=0} Q_k^4)^{1/4} <= H · V_4` (implicit integer endpoints `0 <= x_r < y_r <= n`). Independent Euler–Maclaurin check (`M = 20,000` and `100,000`): `ζ(4/3) = 3.600937750459` (proof: `3.60094`), `H = 3.141483391796 < 3.142`. **Proved.**
- **Step 4 (dyadic bound for `E V_4`).**
  - Extending `ζ` to `N = 2^L` (smallest power of 2 with `N >= n`) only increases `V_4`, and `N < 2n` for all `n >= 1` (`N = n = 1` for `n = 1`).
  - Bottom-up binary decomposition splits any integer interval `(x, y] ⊆ (0, N]` into disjoint dyadic intervals `(m 2^l, (m+1) 2^l]` (`0 <= l <= L`) with at most 2 of each length `2^l`; disjoint original intervals produce pairwise disjoint dyadic pieces.
  - Minkowski in `l^4` over `r` and `(a+b)^4 <= 8(a^4 + b^4)` (from convexity of `x^4`, factor `8^{1/4} = 2^{3/4}`) give `V_4 <= 2^{3/4} sum_{l=0}^L (sum_{|I|=2^l} |ΔP(I)|^4)^{1/4}`.
  - For `ζ_j = E_j - 1`: `E ζ_j = 0`, `E ζ_j^2 = 1`, `E ζ_j^4 = 24 - 24 + 12 - 4 + 1 = 9`. For a sum of `m` i.i.d. copies, `E S_m^4 = 9m + 3m(m-1) = 3m^2 + 6m` (verified algebraically for `m = 1, 2, 3, 5, 10`).
  - Concavity of `x^{1/4}` (Jensen) and `(a+b)^{1/4} <= a^{1/4} + b^{1/4}` yield:
    - First term: `2^{3/4} 3^{1/4} / (1 - 2^{-1/4}) = 13.911464 <= 13.92`.
    - Second term: `2^{3/4} 6^{1/4} = 2.632148` (proof: `2.633`). The function `h(x) = (x+1)2^{-x/4}` has unique critical point `x = 4/ln(2) - 1 ≈ 4.7708`, so its integer max over `L >= 0` is at `L = 5` (`h(4) = 2.5000`, `h(5) = 2.522689 < 2.53`, `h(6) = 2.4749`). Product: `2.633 × 2.53 = 6.66149 <= 6.67` (exact `6.640092`).
    - Sum: `13.92 + 6.67 = 20.59 <= 20.6` (exact `20.551556`).
    - Times `sqrt(2)`: `20.6 × sqrt(2) = 29.1328 <= 29.2` (exact `29.064289`).
  - **Proved.**
- **Step 5 (Doob's `L^2`).** `E max_{0<=i<=n} |P_i| <= sqrt(4 E P_n^2) = 2 sqrt(n)`. Combined: `2 + 3.142 × 29.2 = 93.7464 <= 93.8` (exact `93.304981`). **Proved.**
- **Step 6 (removing `S`).** `S(f - f0) = (g(E) - g(1)) - f0(S - n)`. Independence of `S` and `f`, `f0 < 2`, and `E|S - n| <= sqrt(Var S) = sqrt(n)` give `n E|f - f0| <= E Z + 2 sqrt(n) <= 95.8 sqrt(n) <= 96 sqrt(n)` (exact `95.304981`). **Proved.**
- **Small `n` check (`n = 1, 2`).** Every step holds for `n = 1` (`L = 0, N = 1`, unrelaxed bound `13.151 <= 96`), `n = 2` (`L = 1, N = 2`, `19.964 <= 96`), and across `n = 1..20,000` (max unrelaxed bound `62.626` at `n = 16,385`).

---

## 4. Part (c) and harmonic periods

**Status:** **GAP (can fix: give the fix)** — two minor omissions in `proof.md`.

- **Two-period example (`n/2` at `1`, `n/2` at `3/2`).**
  - Letting `A = sum_{j=1}^{n/2} V_j`, levels `i <= n/2` have only `t = 1` in `(1/2, 1]` giving `<= A <= 1`; levels `i > n/2` have candidates `t = 1, 3/2` in `(3/4, 3/2]`, maximized at `i = n`, yielding `min(1 + (1-A)/2, 1 + A/3) >= 1`.
  - Crossover is at `A = 3/5 = 0.6`. Since `A ~ Beta(n/2, n/2)` has mean `1/2`, variance `1/(4(n+1))`, and `sqrt(n)(A - 1/2) -> N(0, 1/4)`, we have `P(A <= 3/5) -> 1`, so `f = 1 + A/3` with probability `-> 1`.
  - Thus `sqrt(n)(f - 7/6) -> N(0, 1/36)` (sd `1/6`), and delta method on `λ = 1/f` at `f = 7/6` multiplies by `(6/7)^2 = 36/49`, giving limiting sd `6/49 ≈ 0.12245`.
  - **What we ran.** Exact formula verified at `n = 2` (max err `4.44e-16`). At `n = 1000`, `sqrt(n) sd(λ) = 0.12165` vs. `6/49 = 0.12245`, `P(A > 0.6) = 0`.
  - **Minor gap 1:** `proof.md` does not explicitly specify "even `n`" (though `n/2` implies it). **Fix:** state "for even `n`" (or note odd `n` with `⌊n/2⌋` and `⌈n/2⌉` gives the same limit `6/49`; checked at `n = 101`: `sqrt(n) sd(λ) = 0.11893`).
- **Harmonic periods ("zero width" in `claim.md` item 3).**
  - **Minor gap 2:** Stated in `claim.md` item 3, **not stated or proved in `proof.md`**.
  - **Fix (2 lines):** If the periods are harmonic (`T_j` divides `T_i` for all `j <= i`), then at `t = T_i`, `a_j(T_i) = T_j ceil(T_i/T_j)/T_i = 1` for all `j <= i`. Hence `min_{0<t<=T_i} sum_{j<=i} V_j a_j(t) = sum_{j<=i} V_j`, whose maximum over `i` is `sum_{j<=n} V_j = 1`. Thus `f = 1` and `λ = 1` identically (`u* = 1`, width `0`).

---

## 5. Independent Monte Carlo on random and very uneven period families

**Status:** **PROVED** (empirical checks consistent with all theorem bounds)

Ran `audit_check.py` (seed `999123`) using our own `my_f_batch` cross-checked against our own floating-point `my_rta_float` (`0 / 220` mismatches at `n = 16`). Twelve families including extreme unevenness (`extreme_ratio_1e6` scaled to 1000× with jitter, `log_extreme_1e6` over `[1, 10^{3.5}]`, heavy-tailed `pareto_heavy`, `one_huge_tail`, `one_tiny_head`, `staircase_uneven`, `ties_two_clusters`, `geom_ll_worst`, `powers_of_1p01`, two harmonic families, `two_half_1_1p5`) at `n ∈ {2, 16, 64, 200 or 256}`:

| Family | Worst `n` | `u*` | `√n·bias` | `√n·E\|λ-u*\|` | `√n·sd(λ)` | `n·Var(f)` | `(q95-q05)/bound` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `geom_ll_worst` | 256 | 0.6941 | +0.2841 | 0.2841 | 0.0752 | 0.0218 | 0.0268 |
| `pareto_heavy` | 64 | 0.9773 | -0.0605 | 0.1378 | 0.1554 | 0.0278 | 0.0530 |
| `powers_of_1p01` | 200 | 0.7992 | +0.1473 | 0.1572 | 0.1117 | 0.0291 | 0.0420 |
| `ties_two_clusters` | 256 | 0.8857 | +0.0118 | 0.1017 | 0.1264 | 0.0258 | 0.0486 |
| `two_half_1_1p5` | 256 | 0.8571 | +0.0106 | 0.0918 | 0.1150 | 0.0244 | 0.0429 |
| `log_extreme_1e6` | 200 | 0.9375 | +0.0409 | 0.1018 | 0.1219 | 0.0191 | 0.0456 |
| `staircase_uneven` | 200 | 0.8169 | +0.0542 | 0.0883 | 0.0976 | 0.0209 | 0.0374 |
| `extreme_ratio_1e6` | 64 | 0.9240 | +0.0056 | 0.0770 | 0.0947 | 0.0123 | 0.0347 |
| `one_huge_tail` | 16 | 0.9697 | +0.0030 | 0.0825 | 0.1054 | 0.0137 | 0.0373 |
| `one_tiny_head` | 16 | 0.9796 | +0.0002 | 0.0549 | 0.0729 | 0.0061 | 0.0248 |
| `harmonic_2k` / `mixed` | all | 1.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

Global maxima across all 48 cells: `max n·Var(f) = 0.0291 <= 1`, `max √n·E|λ - u*| = 0.2841 <= 96`, `max √n·sd(λ) = 0.1554 <= 1`, `max (q95-q05)/bound = 0.0530 <= 1`. (Note: `pareto_heavy` at `n = 64` exceeds `0.15`, confirming `0.15` in `claim.md` is specific to the author's 12 families, not universal.)

---

## 6. Prior work up to December 2026

**Status:** **GAP (cannot fix)** — original Lehoczky–Sha–Ding (1989) RTSS PDF could not be obtained (404 / Wayback / paywall in `src/` and inaccessible via open search).

- **Lehoczky, Sha, and Ding (RTSS 1989).** We inspected the detailed restatement of their Section 4 **Theorem 1** in Bini & Buttazzo (2005), `bb05.pdf` p. 9 (also `bb05.txt`). It states that for `T_j ~ Uniform[1, B]` (`B >= 1`), as `n -> ∞`, breakdown utilization `U_n^*` converges to:
  - `1` if `B = 1`;
  - `ln(B) / (B - 1)` if `1 < B <= 2`;
  - `ln(B) / (B/⌊B⌋ + sum_{i=2}^{⌊B⌋-1} 1/i)` if `B >= 2`;
  with convergence rate printed as `O(sqrt(n))` (an evident typo in `bb05` for `O(1/sqrt(n))`), giving `≈ 88%` for `50 <= B <= 100` (`0.8734` at `B = 50`, `0.8895` at `B = 100`).
- **Does LSD (1989) Theorem 1 contain `u*`?** Our direct integral calculation shows the `bb05` formula matches **equal/i.i.d. execution times `C_j` independent of `T_j`** with `T_j ~ Uniform[1, B]` (exact to `1e-16` for integer `B >= 2` at `t = B`, and for `1 < B <= 2` at `t = 1`), and equivalently matches **equal utilizations with `T_j ~ log-Uniform[1, B]`** (`0.81393` at `B = 10`, `0.88948` at `B = 100`). It does **not** match equal utilizations with `T_j ~ Uniform[1, B]`: at `B = 1.5, 2, 10, 100`, `u*` converges to `0.7994, 0.7071, 0.7631, 0.7780` vs. LSD `0.8109, 0.6931, 0.8139, 0.8895` (matching `sim_first.txt`'s `unif100: u* = 0.7776`). Also, for non-integer `B > 2` (e.g., `B = 2.5`), `bb05`'s Eq. (5) disagrees slightly (`0.7330` vs. `0.7048`).
  - Thus `bb05`'s restatement does **not** contain the arbitrary fixed-period formula `u*` or explicit `96/sqrt(n)` / `2 sqrt((1-ε)/(ε n))` bounds. Because we did not see the original 1989 paper itself, we cannot rule out an intermediate fixed-period expression or general distribution theorem in LSD's proof.
- **Gopalakrishnan (arXiv:0912.3852; Dagstuhl 10071, 2010).** Verified directly in `src/gopal.txt` and `src/dag.txt`. In `0912.3852` (p. 11–12, 22), Gopalakrishnan conjectures threshold width `O(1/sqrt(n))`, writes *"A closed-form solution for the threshold has been elusive"*, and notes that *"the connection between [breakdown utilization and utilization threshold] needs to be explored"*. At Dagstuhl 10071 (p. 11), he explicitly asks: *"As `n -> ∞`, for a given set of task periods `T_1, ..., T_n`, what is the sharp threshold `u*`?"* for `u` uniform on the simplex. `proof_s16y` directly answers that question and proves the `O(1/sqrt(n))` width conjecture (even non-asymptotically for all `n`).
- **Breakdown utilization & follow-ups up to Dec 2026.** Web searches found citations to Gopalakrishnan (e.g., Müller & Werner differential analysis of EDF vs. RMS) and Bini & Buttazzo (2005), but no paper proving this fixed-period `u*` formula or explicit `1/sqrt(n)` bounds.
- **Bare mathematics.** Lemma 2 is a known 1D weighted Poincaré / Stein-kernel inequality for `Exp(1)` (proved cleanly from scratch here). Efron–Stein, Doob's `L^2` maximal inequality, Hölder, Cantelli, and dyadic `p`-variation (`V_4`) are standard tools; their combination here to avoid a `log n` factor appears clean and self-contained.

---

## 7. Sentence-by-sentence audit of `claim.md`

| Sentence / clause in `claim.md` | Status | Notes |
|---|---|---|
| *"Setting. One preemptive processor, rate-monotonic priorities, n periodic tasks released together, deadlines equal to periods T_1<=...<=T_n."* | **PROVED** | Minor: add `T_1 > 0` and tie-breaking by index (as in `proof.md`). |
| *"Utilizations are uniform on the simplex with total u."* | **PROVED** | Implicitly `u >= 0`. |
| *"Claim. For every n and any periods, let u* = min_i max_{0<t<=T_i} n·t / sum_{j<=i} T_j·ceil(t/T_j)."* | **PROVED** | Exact for all `n >= 1`, all `0 < T_1 <= ... <= T_n`. |
| *"This is where n equal utilizations stop being schedulable."* | **PROVED** | Exact (`u* = n/g(1)`). |
| *"1. The largest schedulable total for a random draw differs from u* by at most 96/√n on average. So u* is the sharp threshold."* | **PROVED** | `E\|λ - u*\| <= 95.305/√n <= 96/√n`; Markov + `u* >= ln 2` gives sharp threshold. |
| *"2. Schedulability probability falls from 1-ε to ε within a u-interval of length at most 2√((1-ε)/(εn))."* | **GAP (can fix)** | Requires `0 < ε < 1/2` (omitted in `claim.md`); quantile proof needs `max(1, Ef - σr)` clamping fix in §2. |
| *"3. The order 1/√n is attained by some periods (half 1, half 3/2). Harmonic periods have zero width."* | **GAP (can fix)** | Both true; `proof.md` should state "even `n`" (or handle odd `n`) and include the 2-line proof for harmonic periods. |
| *"Evidence. Full proof."* | **GAP (can fix)** | Subject to the two minor gaps above. |
| *"The exact schedulability limit of 400 small random sets, in rational arithmetic, matched response-time analysis."* | **PROVED** | Matches `verify.py` (400 sets × 2 scales = 800 checks) and `v.txt` (`PASS ... 800 cases`). |
| *"In simulations (12 period families, n up to 1024) the average offset from u* was at most 0.3/√n and the standard deviation at most 0.15/√n."* | **GAP (can fix)** | Counts match (8 in `sim_first.txt` + 4 in `heldout_out.txt`, max `\|rtn*bias\| = 0.289`, max `rtn*sd = 0.144`). However, those files print signed bias `\|E[λ] - u*\|`, not `E\|λ - u*\|` — clarify "average signed offset" / `\|mean(λ) - u*\|` so readers do not read it as `E\|λ - u*\|` (which `verify.py` only tested up to `0.556/√n`). |
| *"Limits. The constant 96 is crude: item 1 is uninformative below roughly n = 100,000, where only simulation supports it."* | **PROVED** | `1 - ln 2 = 0.30685`, `(96/(1 - ln 2))^2 ≈ 97,877`, `96/√100,000 = 0.3036`. (Note: item 2 is already informative for all `n >= 2`.) |
| *"u* is computed from the periods and need not converge as n grows. Other deadlines or priority orders are not covered."* | **PROVED** | True (e.g., alternating harmonic and Liu–Layland-like families by parity of `n`). |
| *"Closest prior work. Gopalakrishnan (arXiv 0912.3852; Dagstuhl 10071) argued that a sharp threshold exists, asked for its value and conjectured width O(1/√n)."* | **PROVED** | Verified directly in `src/gopal.txt` and `src/dag.txt`. |
| *"Lehoczky, Sha and Ding (1989) showed convergence to a period-determined constant for randomly generated task sets; I saw only its abstract, so the formula may overlap."* | **GAP (cannot fix)** | Honest caveat; Bini & Buttazzo (2005) restates a different model/formula (see §6), but original 1989 PDF remains unseen. |
| *"New: arbitrary fixed periods and explicit 1/√n bounds."* | **PROVED** | Consistent with all accessible literature up to December 2026 (modulo unseen original LSD 1989 PDF). |
