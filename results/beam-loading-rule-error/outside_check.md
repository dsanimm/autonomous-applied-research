> **What this is.** The report of Gemini Helium, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee Report — Worst-Case Error of Adjacent-Span Pattern Loading (`proof_s23x`)

**Overall assessment.** The core mathematics is **sound and verified** independently by symbolic derivation, direct three-moment inversion, and an independent Euler–Bernoulli direct stiffness solver. Every closed-form bound, switch point, attainment beam, and table entry in [proof.md](proof.md) and [claim.md](claim.md) is correct. No counterexample exists to either bound. However, there are a few minor, easily fixable notation/rigor gaps, unstated modeling assumptions, and citation-precision updates (notably that EN 1993-1-1 Annex AB was deleted in the 2022 second edition).

None of the author's checking scripts (`verify.py`, `gp.py`, `scout.py`, `side.py`, `lit.py`) were reused or relied upon.

## Summary of Verdicts

| # | Part | Verdict | Key Finding |
|---|---|---|---|
| 1 | Setting & load formula (2) | **GAP (you can fix it: give the fix)** | Exact algebra (diff = 0). Tiny notation slip: `u_m` must be defined for `j = m`, and `T_1` omits `w/(4Δ)`. State unyielding/no-cantilever/Euler–Bernoulli/non-negative-load assumptions. |
| 2 | Lemma 1 (`T_j <= r^2 u_j / 2`) | **PROVED** | All cases and base cases (`m = 1, 2, 3`, `r = 1`) exact (strict for `j <= m - 2`), modulo defining `u_m` in Part 1. |
| 3 | Theorem 1 (Rule 1) | **PROVED** | Upper bound, switch at `r = 3/2`, attainment by pinned `r, a, 1 | 1, a, r`, and all numerical values verified to machine precision (`2.22e-16`). |
| 4 | Section 3 (`n < 6`, pinned ends) | **PROVED** | All splits checked; pinned `n = 4, 5` exact to `2.22e-16`. Confirmed the `(pinned outer ends)` qualifier is necessary (`n = 4` F-P exceeds the pinned formula). |
| 5 | Theorem 2 (Rule `k`) | **GAP (you can fix it: give the fix)** | Formulas (4)–(6), `k = 2` closed form, `r_crit = 4.293320...`, attainment, and Section 5 table are exact. Replace "first-order conditions" with box-constrained KKT conditions. |
| 6 | Independent stiffness search | **PROVED** | No violation of either bound across `n = 3..10`, P-P / F-F / F-P, and 500 random sprung beams. Whole-beam max for `n = 5..8, r <= 3` peaked at `+10.9567%` (`n = 8, r = 3`, just under 11%). |
| 7 | Dead load & limits sentence | **GAP (you can fix it: give the fix)** | `G >= 0` proof exact; genuine `G < 0` counterexample exceeds `F(3)` (`3.015 > 2.201`). Add uniform `γ_G` caveat and missing modeling exclusions. |
| 8 | Prior work & code clauses | **GAP (you can fix it: give the fix)** | No prior closed-form worst-case factor found in searched literature. ACI 318-14 6.4.2(b) exact; EN 1993-1-1 AB.2 must specify **:2005** (removed in 2022); clarify Gallet et al. metric & 2024 *Structures* version. |
| 9 | Every sentence of `claim.md` | **GAP (you can fix it: give the fix)** | All mathematical claims and rounded numbers are TRUE. Small wording, scope, and edition-year refinements recommended. |

---

## Detailed Findings

### 1. Setting and Load Formula (2) — **GAP (you can fix it: give the fix)**
- **Three-moment equation & BC check.** With hogging moments positive and downward uniform load `w`, slope compatibility at interior support `i` between spans `p` and `q` gives `p M_{i-1} + 2(p+q) M_i + q M_{i+1} = (w_p p^3 + w_q q^3)/4`. At a sprung outer end with rotational stiffness `k_r` (`M_end = k_r θ_end`), multiplying by `6EI` gives `(2 a_m + κ) M_end + a_m M_prev = w a_m^3 / 4` with `κ = 6EI / k_r >= 0`. Limits `κ -> ∞` (pinned, `c_m = 0`) and `κ = 0` (fixed, `c_m = 1/2`, reproducing `M = w L^2 / 12` for equal spans) match.
- **Symbolic verification.** In `referee_sym.py`, solving the 5×5 symbolic three-moment system for a `b2, b1 | a1, a2, a3` beam (pinned left, sprung right) gave exact difference `0` against formula (2) and `Δ - (u_1 + u'_1) = 0`. Equal 2-span fixed-fixed check (`M_0 = 1/24` for load on one span) matched directly.
- **Signs & partial loading.** From `x_j = -c_j x_{j-1}` and `0 <= c_j <= 1/2`, span `j` contributes `(w_j/4Δ)(-1)^{j-1} c_1...c_{j-1}(1-c_j) a_j^3`, strictly positive for odd `j` and strictly negative for even `j`. For a unit point load at distance `z` from the inner end of span `j` (`L = a_j`), the deflection/influence kernel `z(L-z)[(2L-z) - c_j(L+z)]/(6L)` satisfies `y'' = -[(1-z/L) - c_j z/L]`, `y(0) = y(L) = 0`, bracket `>= 1.5(L-z) >= 0`, and `∫_0^L (kernel·6/1) dz = (1-c_j)L^3/4` (verified symbolically). Thus arbitrary patch loads `0 <= w(z) <= w` are dominated by full-span loading.
- **Fixes (minor notation/wording):**
  1. Line 8 of [proof.md](proof.md) says *"For `j < m` define `u_j = a_j(2-c_j), c_j = a_j/(2a_j+u_{j+1})`."* Change to: define `u_j = a_j(2-c_j)` for all `1 <= j <= m` (since `u_m` is used in `(1)` for `j = m-1` and in Lemma 1's base case `j = m`), and `c_j = a_j/(2a_j+u_{j+1})` for `j < m`.
  2. Line 24 writes *"the true maximum on one side is `T_1`."* Change to *"is `(w/4Δ) T_1`"*.
  3. Explicitly state: no cantilevers beyond outer supports, Euler–Bernoulli theory (shear deformation neglected), unyielding supports, and non-negative downward load `0 <= w(z) <= w`.
  4. Reconcile *"knife-edge supports"* in [claim.md](claim.md) with outer ends pinned/fixed/sprung in [proof.md](proof.md) (the theorem is stronger than knife-edge outer ends because fixed/sprung ends give strictly smaller ratios).

### 2. Lemma 1 (`T_j <= r^2 u_j / 2`) — **PROVED**
- **Base cases (`j = m`, `j = m-1`).** `T_j = (1-c_j)a_j^3 <= r^2 a_j (1-c_j/2) = r^2 u_j / 2` since `a_j <= r` and `c_j >= 0`. (Requires `u_m = a_m(2-c_m)`, noted in Part 1.)
- **Smallest values.** For `r = 1` (`a_j = 1`): `m = 1` gives `T_1 = 1 - c_1 <= 1 - c_1/2 = u_1/2` (equality iff pinned `c_1 = 0`); `m = 2` has `j = 2` same and `j = 1` strict (`c_1 > 0`); `m = 3` pinned has `T_3 = 1 = u_3/2`, `T_2 = 1-c_2 < 1-c_2/2`, and `T_1 = 1 - (3/4)c_1 < 1 - (1/2)c_1 = u_1/2`.
- **Inductive step (`j <= m-2`).** `c_j c_{j+1} > 0` because `j < j+1 < m`. Both cases are airtight:
  - `a >= r/2`: `h = 1/(2/u_{j+2} + 1/a_{j+1})` increases in `a_{j+1} <= r` and `u_{j+2} <= 2r`, so `h <= r/2 <= a`; `(1-c)a(a/r)^2 + ch/2 <= (1-c)a + ca/2 = a(1-c/2)` (in fact strict for all `j <= m-2`, since `a = r` gives `h < a` and `a = r/2` gives `(a/r)^2 = 1/4 < 1`).
  - `a < r/2`: `h < a_{j+1}`, `u_{j+1} >= 1.5 a_{j+1}`, so `ch < a·a_{j+1}/(1.5 a_{j+1}) = 2a/3`; RHS − LHS `> a[5/12 - c/4] >= (7/24)a > 0`.

### 3. Theorem 1 (Rule 1) — **PROVED**
- Algebraic identities for `X/Y` and `u_2` verified symbolically (diff = `0`).
- Monotonicity: `(X+X')/(Y+Y') <= max(X/Y, X'/Y')` holds for `Y, Y' > 0`, `X, X' >= 0`; denominator strictly increases in `a_1 >= 1`; applying Lemma 1 gives `(r^2 u_3/2)/(α + β u_3)` with `α, β > 0`, strictly increasing in `u_3 <= 2r`.
- Switch at `r = 3/2`: minimizing `3a_2 + 2r/a_2` on `[1, r]` yields `a_2^* = sqrt(2r/3)` for `r >= 3/2` (always `< r` since `r >= 1 > 2/3`) and `a_2^* = 1` for `r <= 3/2`. Both branches give denominator `14` and derivative `6` at `r = 3/2` (`C^1` smooth).
- **Exact values and 6-span pinned attainment (`r, a, 1 | 1, a, r`, `a = max(1, sqrt(2r/3))`):**
  - `r = 1`: `F = 12/11 = 1.0909090909` (`1.091`)
  - `r = 1.5`: `F = 139/112 = 1.2410714286` (`1.241`)
  - `r = 2`: `F = 33/13 - 8√3/13 = 1.4725841184` (`1.473`)
  - `r = 3`: `F = 251/62 - 81√2/62 = 2.2007855072` (`2.201`)
  - Direct 5×5 matrix solve matched `F(r)` to `<= 2.22e-16` at `r = 1, 1.2, 1.5, 2, 3, 10`.
- `F(r)` strictly increases with `r` and grows like `r^2/4 -> ∞`. Note that fixed/sprung outer ends give strictly smaller ratios than pinned. For *fixed* `n >= 7`, inequality is strict (maximum over *at most* `n` spans is `F(r)`).

### 4. Section 3 (`n < 6`, pinned outer ends) — **PROVED**
- **All splits checked:**
  - `n = 2`: `(1, 1)` — no side has `>= 3` spans; error `0`.
  - `n = 3`: `(1, 2)` — no side has `>= 3` spans; error `0`.
  - `n = 4`: `(2, 2)` gives `0`; `(1, 3)` gives `B = b_1^3 >= 1` (`B_0 = 1`), `Q` identity verified (diff = `0`), bound `r^3/(6 + 8r + 12√r)` attained by `1 | 1, √r, r` (since `1 <= √r <= r`).
  - `n = 5`: `(1, 4)` has `B_0 = 1` (gives the same upper bound as `n = 4`, strictly dominated by `(2, 3)` because `D(B_0, a_2)` strictly increases in `B_0`); `(2, 3)` has `B = b_1^3[1/2 + b_2/(2(b_1+b_2))] >= 3/4` (`B_0 = 3/4`). Minimizing `5.25 a_2 + 5r/a_2` gives `a_2^* = max(1, sqrt(20r/21))`, switching at `r = 21/20 = 1.05` (both branches equal `22.85` at `1.05`).
- Direct solves matched theory to `<= 4.4e-16` across `r = 1, 1.04, 1.05, 1.2, 1.5, 2, 3, 5`.
- **Necessity of `(pinned outer ends)`:** with a fixed left end and pinned right end (`F-P`), `m' = 1` gives `B = b_1^3/2 >= 1/2 < 1`, so `n = 4` exceeds Section 3's pinned bound (`5.405%` vs `3.846%` at `r = 1`; `28.571%` vs `20.528%` at `r = 2`; `73.576%` vs `53.166%` at `r = 3`), while staying well below Theorem 1.

### 5. Theorem 2 (Rule `k`) — **GAP (you can fix it: give the fix)**
- **Formulas (4)–(6).** Algebra verified directly: `(1-c_j)V_j = V_j - V_{j+1} = D_j`, recurrence (5) produces posynomials affine in `u` with strictly positive constant and `u`-coefficients, only `a_1^3 D_1` involves `a_1` and increases in `a_1 >= 1`, and Lemma 1 + `u <= 2r` give (6), attained by the symmetric pinned `(4k+2)`-span beam.
- **Convexity wording fix.** [proof.md](proof.md) states *"In the variables `log a_i`, `log P_k` is convex (a log-sum-exp), so any point meeting the first-order conditions is a global minimum."* On the box `[1, r]^{2k-1}`, specify **KKT (box-constrained first-order optimality) conditions**: `∂(log P_k)/∂(log a_i) >= 0` at `a_i = 1`, `<= 0` at `a_i = r`, and `= 0` for `1 < a_i < r` (and note `∂(log P_k)/∂(log a_i)` shares the sign of `∂P_k/∂(log a_i)`). The proof's actual verification for `k = 2` *does* check the KKT signs properly.
- **Closed form for `k = 2`.** Symbolically in `referee_sym.py`:
  - `P_2 - [(3a_4+4r)G + (1+r/a_4)D] = 0`, `G(1,1) = 12`, `D(1,1) = 40`, `P_2(1,1,a_4) = 36a_4 + 48r + 40 + 40r/a_4`.
  - Log-derivatives at `(1, 1, a_4)`: `log a_2 -> 3a_4 + 4r + 6 + 6r/a_4 > 0`; `log a_3 -> -9a_4 - 12r + 24 + 24r/a_4`; `log a_4 -> 36a_4 - 40r/a_4`.
  - For `1 <= r <= 10/9`, `d/d(log a_4) <= 0` on `[1, r]`, so `a_4^* = r` and `d/d(log a_3) = 48 - 21r > 0`.
  - For `r >= 10/9`, `a_4^* = sqrt(10r/9) ∈ [1, r]` has `d/d(log a_4) = 0`, and `d/d(log a_3) = 3(8 + 1.4√10 s - 4s^2)` (`s = √r`), nonnegative up to `s_crit = (1.4√10 + √147.6)/8 = 2.072032845378`, i.e. **`r_crit = 4.293320112326`** (so `proof.md`'s `r <= 4.293` and `claim.md`'s `r <= 4.29` are both valid). Above `r_crit`, the closed form *underestimates* `E_2(r)` (e.g., at `r = 4.5`, optimal `a_3 = 1.0061 > 1` lowers `P_2` from `416.9969` to `416.9914`).
- **Box corners & attainment.** Multi-start L-BFGS-B in log space (all 8 corners + 30 random starts) confirmed no corner or interior point beats the closed form on `[1, 4.293]`. Direct 10-span matrix solves matched `E_2(r)` to `<= 2.01e-16` at `r = 1, 10/9, 1.2, 1.5, 2, 3, 4.29`.
- **Extra spans & Section 5 table.** One-sided 3rd-span excess `f/(2+f)` equals `4.3478%` (`4.3%`) at `r = 1` and `19.1130%` (`19.1%`) at `r = 2`. High-precision checks for Section 5 (with convex tangent-plane lower bounds for `k = 3`, matching to `0.00000%`):

| `r` | `k = 1` (%) | `k = 2` (%) | `k = 3` (%) (computed) | `proof.md` `k = 3` |
|---:|---:|---:|---:|---:|
| 1.0 | 9.0909 | 0.6098 | 0.04357298 | 0.0436 |
| 1.2 | 14.1639 | 0.9561 | 0.06848802 | 0.0685 |
| 1.5 | 24.1071 | 1.6467 | 0.11854343 | 0.1185 |
| 2.0 | 47.2584 | 3.2877 | 0.23904606 | 0.2390 |
| 3.0 | 120.0786 | 8.5591 | 0.63508477 | 0.6351 |

### 6. Independent Stiffness-Method Search — **PROVED**
An independent Euler–Bernoulli direct stiffness solver (rotational DOFs, fixed-end moments `±wL^2/12`) was written in `fast_search.py` and validated against the equal 3-span solution (`0.1 wL^2`), three-moment residuals (`< 1e-12`), and an independent three-moment cross-checker in `verify_beam_max_final.py`.

- **Per-support Rule 1 (`n = 3..10`, `r ∈ {1, 1.5, 2, 3}`, P-P / F-F / F-P) & 500 random sprung-end beams (`n = 3..10`, `r <= 4`):** Zero violations (`max(ratio - F_1) = 0.00e+00`). P-P `n = 6` attained `F_1(r)` to 6 decimals at every `r`; F-F and F-P were strictly lower for `n >= 6` (e.g., at `r = 3`, `n = 6`: P-P `2.200786`, F-P `1.972866`, F-F `1.735756`).
- **Per-support Rule 2 (`n = 5..10`, `r ∈ {1, 1.5, 2, 3, 4.29}`, P-P / F-F) & 500 random sprung-end beams:** Zero violations (`max(ratio - (1+E_2)) = 0.00e+00`). P-P `n = 10` attained `1 + E_2(r)` to 6 decimals at every `r`.
- **Whole-beam largest interior support moment (Rule 1):**
  - Within the stated range (`n = 5..8, r <= 3`), **no beam exceeded 11%**, though `n = 8, r = 3` came within `0.043 pp`:
    - `n = 5, r = 3` P-P: `+6.1076%`
    - `n = 6, r = 3` P-P: `+10.5767%` (`[2.6869, 1.7835, 3.0, 1.0, 1.5624, 2.7058]`)
    - `n = 7, r = 3` P-P: `+10.4175%`
    - `n = 8, r = 3` P-P: **`+10.95670%`** (`[2.6766, 1.8062, 3.0, 1.8180, 2.9911, 1.0, 1.5216, 2.7007]`, `r_act = 2.9999`; cross-checked by 3-moment solver: `max_true` at `S = 5`, `max_rule` at `S = 7`). F-P: `+10.83553%`; F-F: `+10.78069%`.
  - Including *outer fixed support moments* (exhaustive binary `{1, 3}` for `n = 5..8`): at most `+7.7274%`.
  - **Outside the stated range**, 11% *is* exceeded:
    - `n = 8, r <= 10` P-P: **`+11.04867%`** (`r_act = 3.5685`, `[3.1931, 1.9105, 3.5685, 2.1476, 3.4974, 1.0, 1.7548, 3.1926]`)
    - `n = 10, r <= 3` P-P: **`+11.12975%`** (`r_act = 2.8237`, `[2.4811, 1.5182, 2.7797, 1.6361, 2.7681, 1.0, 1.4017, 2.8237, 1.3059, 2.4910]`)
  - Whole-beam max for Rule 2 at `r = 3` (`n <= 10`): at most `+0.7032%`.
  - Note: this is a numerical search, not a proof, so a slight exceedance above 11% for `n = 8, r <= 3` cannot be ruled out rigorously, though deep multi-start polishing plateaued at `+10.95670%`.

### 7. Dead Load and Limits Sentence — **GAP (you can fix it: give the fix)**
- **Dead load (`G >= 0`).** Exact: `(G + (1+E)Q)/(G+Q) <= 1+E` for `G >= 0, Q > 0`.
- **Counterexample for `G < 0` (dead load sagging at `S`).** For the pinned 6-span beam `[3, 3, 1, 1, 3, 3]` at `S = 3` (`r = 3`, `F(3) = 2.2008`): `M_dead(w_D=1) = -0.134259` (sagging), `M_r1(w_L=1) = 0.115741`, `M_true(w_L=1) = 0.240741` (live ratio `2.0800 <= 2.2008`). With `w_L/w_D = 2.5`, total Rule 1 moment is `0.155093` vs total true `0.467593`, giving total ratio **`3.0149 > 2.2008`**.
- **Fixes:**
  1. Note that Section 6 assumes the **same dead-load factor `γ_G`** on all spans (if unfavorable/favorable `γ_G` differs between loaded and unloaded spans, the differential `Δγ_G G_k` acts like variable load).
  2. Add missing exclusions to [claim.md](claim.md)'s limits sentence: no cantilevers, unyielding supports (no settlement), Euler–Bernoulli theory (no shear deformation), non-negative live load (no uplift), and linear elastic response (no plastic redistribution). Also qualify *"members sized by that moment are much less affected"* as applying to *prismatic* beams sized by their largest interior support moment (not locally reinforced/curtailed sections such as RC top steel at each support).

### 8. Prior Work and Code Clauses (up to 22 December 2026) — **GAP (you can fix it: give the fix)**
- **ACI 318-14 6.4.2(b)** *(verified via web search and `sp.txt`, read directly)*: Exact — *"Maximum negative `M_u` at a support occurs with factored `L` on adjacent spans only."* (Retained in ACI 318-19 6.4.2(b).) Note ACI 318 applies to one-way slabs/beams in reinforced concrete frames.
- **EN 1993-1-1 AB.2** *(verified via web search)*: Matches **EN 1993-1-1:2005 Annex AB (informative), Clause AB.2(1)B(b)** — *"any two adjacent spans carrying the design permanent and variable loads (`γ_G G_k + γ_Q Q_k`), all other spans carrying only the design permanent load (`γ_G G_k`)"*, NOTE 1: *"b) to hogging moments"*, explicitly *"without cantilevers on which uniformly distributed loads are dominant"*. **Important fix:** specify **`:2005`** — in second-generation **EN 1993-1-1:2022**, Annex AB was **removed** (summary read via web search of EU/CEN transition notes; full EN text not accessed).
- **Related codes** *(summaries via web search; full standards not accessed)*: EN 1992-1-1:2004 Clause 5.1.3(1) Note has the parallel simplified arrangement (alternate spans + any two adjacent spans, with `γ_G G_k + γ_Q Q_k`). Historical BS 8110 Clause 3.2.1.2 prescribed adjacent *plus alternate* spans beyond them for max hogging.
- **Gallet et al. (`arXiv:2305.02211v1`, Feb 2023)** *(read directly in `gallet.txt` and published journal version *Structures* 68 (2024) 107069 in `wr.txt`)*: Accurately states that `k_max = 1` (equated by Gallet et al. to EN 1993-1-1 AB.2) reaches `ε_max = 50%` and more on heterogeneous Sets 2–4 (uniformly sampled span/UDL grids) and `20%` on homogeneous Set 1, with no closed-form worst-case bound or extremal beam. **Fix:** cite the 2024 *Structures* version as well (`doi:10.1016/j.istruc.2024.107069`), and clarify that Gallet's metric is *steel ULS utilisation ratio* (with permanent load `G_k`, varying `Q_{k,i}`, varying `I_i`, sagging+hogging, and Timoshenko shear), not pure live-load hogging moment ratio.
- **Later Gallet et al. papers** *(abstracts/summaries only via web search — full texts NOT read)*: Gallet et al. (2024), *"Machine learning for structural design models of continuous beam systems via influence zones"*, `arXiv:2403.09454` / *Inverse Problems* 40(5), 055011 (ML predictor CBeamXP); Smyl et al. (2025), *OpenPyStruct*, *Engineering Structures* 343, 120869. Neither reports a closed-form worst-case factor.
- **Earlier interval-bound papers** *(citations/abstracts only — NOT read in full)*: Koyluoglu, Cakmak & Nielsen (1995), *J. Eng. Mech.* 121(11):1149–1157; Mullen & Muhanna (1999), *J. Struct. Eng.* 125(1):98–106. Both compute interval/fuzzy FEM bounds on given systems, not closed-form worst-case ratios over `r`.
- **Novelty verdict:** No exact equivalent of `F(r)` or `E_2(r)` was found in web-searched literature up to 22 Dec 2026. Older print-only textbooks (e.g., Kleinlogel, Anger, Timoshenko, Ghali & Neville) were not read and remain unsearched.

### 9. Sentence-by-Sentence Audit of `claim.md` — **GAP (you can fix it: give the fix)**

| Sentence in `claim.md` | Status | Note / Suggested Fix |
|---|---|---|
| "Take a continuous beam on knife-edge supports with constant EI, equal uniform live load available on every span, and longest/shortest span at most r." | Minor gap | Add: unyielding, no cantilevers, Euler–Bernoulli, non-negative downward load (`r >= 1`); note outer ends may also be fixed/sprung. |
| "At any interior support, the true maximum live-load hogging moment is at most F(r) times the value from loading only the two adjacent spans (ACI 318-14 6.4.2(b); EN 1993-1-1 AB.2):" | Minor gap | True. Change `EN 1993-1-1 AB.2` to `EN 1993-1-1:2005 AB.2` (deleted in 2022 edition); note AB.2 includes permanent load `γ_G G_k`. |
| "F = 1 + r³/(5+6r) for r ≤ 1.5" | Exact | Verified (`1 <= r <= 3/2`). |
| "F = 1 + r³/(2+4r+2√(6r)) for r ≥ 1.5" | Exact | Verified (`r >= 3/2`, `C^1` match at `1.5`). |
| "This holds for any number of spans; a six-span beam attains it." | Exact | True for all `n >= 2`; pinned `r, a, 1 | 1, a, r` attains it. |
| "F is 1.091, 1.241, 1.473 and 2.201 at r = 1, 1.5, 2 and 3, and grows without limit." | Exact | `1.0909, 1.2411, 1.4726, 2.2008`; `F(r) ~ r^2/4 -> ∞`. |
| "Also loading the third span out on each side cuts the worst excess to r³/(40+48r+24√(10r)) for 10/9 ≤ r ≤ 4.29: 1.6%, 3.3% and 8.6% at r = 1.5, 2 and 3." | Exact | Clarify "positions 1 and 3 on each side" (i.e., leaving span 2 unloaded). Exact `r_crit = 4.293320...`; exact `1.647%, 3.288%, 8.559%`. |
| "Evidence. Written proof; exact checks; 60,000 random beams from a separate stiffness solver, none above either bound." | Author summary | Independently re-verified here (not by reusing `verify.py`). |
| "Limits. Column stiffness, varying EI and unequal load intensities are excluded." | Minor gap | Also exclude cantilevers, support settlement, shear deformation, uplift, plastic redistribution. |
| "Dead load is covered only where its own support moment is hogging." | Minor gap | True assuming uniform dead-load factor `γ_G` on all spans. Verified counterexample when `G < 0`. |
| "The bound is per support: in a numerical search (5–8 spans, r ≤ 3) the beam's *largest* support moment exceeded the rule's by at most 11%; members sized by that moment are much less affected." | Holds narrowly | Peak found for `n = 8, r = 3`: `+10.9567%` (only `0.043 pp` below 11%). Exceeds 11% for `n = 8, r = 10` (`+11.049%`) and `n = 10, r = 3` (`+11.130%`). Qualify "members" as *prismatic* beams sized by peak support moment. |
| "Closest work. Gallet et al. (arXiv 2305.02211) sampled random beams and reported utilisation errors of 50% and more for this rule, without a worst-case bound or extremal beam. I found none elsewhere; older textbooks were not searched." | Minor gap | Accurate; add *Structures* 68 (2024) 107069 and note Gallet's metric includes varying `Q_{k,i}`, `I_i`, `G_k`, sagging, and shear. |

---

## Scripts and Commands Run

All scripts saved inside ``:
- `referee_sym.py` — SymPy checks of 3-moment system, (1)–(6), partial-loading kernel, `X/Y`, `Q`, `P_2`, log-derivatives, exact `r_crit`, exact radicals for `F(r)`, 6-/10-span direct solves, `n = 4, 5` pinned and fixed checks, multi-start `P_2` box search, and `k = 3` convex lower bounds.
- `fast_search.py` — Independent Euler–Bernoulli direct stiffness solver; Rule 1 (`n = 3..10`, `r ∈ {1, 1.5, 2, 3}`, P-P/F-F/F-P), Rule 2 (`n = 5..10`, `r ∈ {1, 1.5, 2, 3, 4.29}`, P-P/F-F), 500 random sprung-end beams, whole-beam max search, exhaustive binary `{1, 3}` search (`n = 5..8`, incl. outer fixed ends), deep `r = 3` search (`n = 5..10`) + Rule 2, `k = 3` 8-dp check.
- `verify_beam_max_final.py` — Independent 3-moment cross-check & tight Nelder–Mead polish of `n = 6, 8, 10` whole-beam max candidates (`r = 3` and `r = 10`) plus equal-span `n = 3..10` values.
- One-line Python commands inspecting `src/gallet.txt`, `src/wr.txt`, `src/sp.txt`, and computing the `G < 0` dead-load sagging counterexample (`[3, 3, 1, 1, 3, 3]`, `S = 3`).
- Web searches verifying ACI 318-14 6.4.2(b), EN 1993-1-1:2005 AB.2 and EN 1993-1-1:2022 Annex AB removal, EN 1992-1-1 5.1.3, BS 8110 3.2.1.2, Gallet et al. (2023/2024/2025), and Mullen & Muhanna (1999).
