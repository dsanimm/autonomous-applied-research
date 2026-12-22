> **What this is.** The report of Gemini Helium, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee Report: `proof_s21y` (Line Planning on All Lines)

Date: 2026-12-22
Folder reviewed: ``
Files read: `claim.md`, `proof.md`, `verify.py`, `run.log`.
Independent scripts written & executed: `out/referee_check.py`, `out/extra_check.py` (do not reuse `verify.py`).

## Overall Summary

Both core mathematical claims are **TRUE**, and the proofs in `proof.md` are genuinely sound and well-structured — including the elementary Claim B proximity proof and the elementary pigeonhole exchange proof for Theorem 2. There are **no fatal errors** and **no counterexamples**. The gaps found are small expositional/specification omissions and **important citation/prior-art issues**: most notably, `arXiv:1712.08923` (Aliev, De Loera, Eisenbrand, Oertel, Weismantel, 2017/2018) **already implies Claim 2** (with half the constant: `m·log₂(4m)` vs `< 2m·log₂(4m)`), `claim.md` cites `O(n·b³)` for trees when ATMOS 2022 Theorem 12 gives `O(n·b³)` for the *cost* and `O(n³·b³)` for a *line concept*, and `proof.md`'s citation "Torres, Torres, Borndörfer, Pfetsch, Proposition 7" does not match ATMOS 2008 (which has Propositions 1–6, with Prop. 3 proving NP-hardness on trees).

| # | Part | Verdict |
|---|------|---------|
| 1 | The setting | **GAP (can fix)** |
| 2 | Lemma 0 (no upper bound) | **PROVED** |
| 3 | Theorem 1, Step 1 (b-matching reduction) | **PROVED** |
| 4 | Theorem 1, Step 2 (poly-time b-matching) | **GAP (can fix)** |
| 5 | Theorem 1, Step 3 (line reconstruction) | **PROVED** |
| 6 | Theorem 2 (support bound & NP membership) | **PROVED** |
| 7 | Independent computational test | **PROVED** |
| 8 | Prior work up to 2026-12-22 | **GAP (can fix)** |
| 9 | Every sentence of `claim.md` | **GAP (can fix)** |

---

## 1. The Setting — **GAP (can fix)**

Comparison with Heinrich, Schiewe, and Seebach, *Algorithms and Hardness for Non-Pool-Based Line Planning*, OASIcs ATMOS 2022, Vol. 106, Paper 8 (`10.4230/OASIcs.ATMOS.2022.8`, read in full via `out/_refs/atmos2022.pdf`):

- **Matches:** Undirected finite simple graph `G = (V, E)`, simple paths as lines, integer bounds `0 ≤ l_e ≤ u_e` (ATMOS 2022 uses `f_e^min ≤ f_e^max` with `f_e^min = 0` allowed, e.g. p. 8:4 Thm. 2 proof), nonnegative costs `c_e, cfix (= a), dfix (= d) ≥ 0`, exact cost formula `d·|supp f| + Σ_p f_p (a + Σ_{e∈p} c_e)`, and optional `u_e = ∞` (cf. ATMOS 2022 Thm. 3 and Lemma 6).
- **One-edge lines:** Allowed in both (`|E(p)| ≥ 1` in `proof.md`). ATMOS 2022 Section 6 allows zero-edge lines inside its DP, which cover nothing and cost `a ≥ 0`, so dropping them preserves the optimum (matches `proof.md`).
- **Existence of optimum / feasible plan:** Under `0 ≤ l_e ≤ u_e`, the plan placing frequency `l_e` on each one-edge line `{e}` (omitting edges with `l_e = 0`) is always feasible; combined with Lemma 0, finitely many plans remain, so an optimum exists.
- **Zero bounds:** If `l_e = 0` for all `e`, the empty plan (`|supp f| = 0`, cost `0`) is feasible and optimal. Tested explicitly in `out/referee_check.py` Test 1 & Test 2.
- **`m = 1`:** Handled cleanly (`N = 1`, no join arcs, unique simple path `{e}`, optimal cost `0` if `l_e = 0` else `d + (a + c_e)l_e`). Tested for `(l, u) ∈ {(0,0),(0,5),(0,∞),(1,1),(4,9),(4,∞)}` with rational costs.
- **Minor gaps (fix):**
  1. **Infeasible inputs:** Both ATMOS 2022 and `proof.md` build `l_e ≤ u_e` into the instance definition. If decision inputs may violate `l_e ≤ u_e` (or have `K < 0`), add one sentence: check `0 ≤ l_e ≤ u_e` for all `e` and `K ≥ 0` first and reject in linear time if violated.
  2. **`m = 0`:** ATMOS 2022 allows non-empty graphs with `n ≥ 1, m = 0`; `proof.md` assumes `m ≥ 1`. Add one sentence noting `m = 0` is trivially solved by the empty plan (cost `0`).
  3. **Rational vs real costs:** ATMOS 2022 writes `R_≥0` for costs; binary encoding requires rational costs `Q_≥0` (and `K ∈ Q_≥0` in the decision problem), which `proof.md` correctly uses (though it should also state `K` is rational in binary).
  4. **Clarify `f_p ∈ Z_{≥1}`:** `proof.md` correctly says positive integer frequencies for finitely many lines (empty plan allowed when all `l_e = 0`).

---

## 2. Lemma 0 (No Upper Bound) — **PROVED**

Every step holds without exception:
1. If some line `p` in `supp f` has `F_e > l_e` for all `e ∈ p`, decreasing `f_p` by 1 (and deleting `p` at `0`) preserves `l_e ≤ F_e ≤ u_e` (since `F_e` is integer, `F_e > l_e ⇒ F_e − 1 ≥ l_e`).
2. By (1), the change in cost is `−a − Σ_{e∈p} c_e` (minus `d` if `p` is deleted), which is `≤ 0` since `a, c_e, d ≥ 0`.
3. Total frequency `Σ_p f_p ∈ Z_{≥0}` strictly decreases by 1, so the process terminates.
4. At termination, every remaining line `p` contains at least one tight edge `e` with `F_e = l_e` (note `p` has at least one edge by definition!). Assigning each remaining line to one such tight edge `g` gives `Σ_{p assigned to g} f_p ≤ Σ_{p ∋ g} f_p = F_g = l_g`. Summing over `g ∈ E` gives `Σ_p f_p ≤ Σ_g l_g`, hence `F_e ≤ Σ_p f_p ≤ Σ_g l_g` for every `e`.
5. When all `l_e = 0`, no line can stay with a tight edge of load `0`, so termination leaves the empty plan (`Σ_p f_p = 0 = Σ_g l_g`).
6. Since `l_g ≥ 0` and `l_e ≤ u_e`, `max(l_e, Σ_g l_g) = Σ_g l_g` and `l_e ≤ min(u_e, Σ_g l_g) ≤ u_e`. The reduced upper bounds keep the optimum unchanged (decreasing `u_e` cannot lower OPT; applying Lemma 0 to any optimal plan yields a feasible plan respecting `min(u_e, Σ_g l_g)` at no higher cost). Bit length of `Σ_g l_g` is at most `max_g |l_g| + ⌈log₂ m⌉`, polynomial in the input.
7. Finitely many simple paths and bounded integer frequencies `{0, …, Σ_g l_g}` guarantee a finite nonempty feasible set, so an optimum exists.

Verified numerically (without assuming Lemma 0) against an explicit higher-cap MILP in `out/referee_check.py` Test 1.

---

## 3. Theorem 1, Step 1 (Matching of Edge Ends) — **PROVED**

Both directions of Claim A and the cost/graph translation are completely sound:
- **Forward direction (feasible `(F, x)` ⇒ feasible plan):** Create `F_e` copies of each edge `e`. Condition (2), `Σ_{g ∈ E(v)\{e}} x_{v,{e,g}} ≤ F_e`, ensures we can reserve disjoint sets of `x_{v,{e,g}}` ends of `e` at `v` and pair them bijectively with reserved ends of `g` at `v` for each unordered pair `{e, g} ⊆ E(v)`. Each edge copy has 2 ends and each end is used at most once, so components of the joined graph are sequences or closed sequences of copies.
  - **No self-joins:** Joins connect ends of two *distinct* edges `e ≠ g` at a shared vertex `v`.
  - **Simple paths, no closed components:** Each copy is entered and left at distinct endpoints (each end used at most once), and consecutive copies are distinct edges. So each component gives a non-backtracking walk `v_0, e_1, v_1, …, e_k, v_k` (`k ≥ 1`, `e_i ≠ e_{i+1}`). If any vertex repeated, a shortest repeated subwalk `v_i, …, v_j` (`i < j, v_i = v_j`) cannot have `j − i = 1` (no loops), cannot have `j − i = 2` (simple graph ⇒ `e_{i+1} = e_{i+2}`, immediate reversal), and for `j − i ≥ 3` is a simple cycle — impossible in a tree. Hence no vertex repeats and no component is closed; every component is a simple path (line) with `≥ 1` edge.
  - **Loads & total frequency:** Every copy of `e` lands in exactly one component, and no component contains two copies of `e` (no repeated vertices), so edge `e`'s load is exactly `F_e`. Because there are no closed components, the join graph on `Σ_e F_e` copies is a forest with `Σ_v Σ_{{e,g}} x_{v,{e,g}}` edges, so its number of components (total frequency) is `Σ_e F_e − Σ_v Σ_{{e,g}} x_{v,{e,g}}`.
- **Converse (feasible plan ⇒ feasible `(F, x)`):** Set `F_e = Σ_{p∋e} f_p` and `x_{v,{e,g}} = Σ_{p∋e,g} f_p` (unordered pair `{e, g} ⊆ E(v)`). Since each line is a simple path, a line through `e` can contain at most one other edge `g ∈ E(v) \ {e}` (`deg_p(v) ≤ 2`), giving (2). A line of `k ≥ 1` edges has `k − 1` consecutive pairs, so `Σ x = Σ_p f_p(|E(p)| − 1) = Σ_e F_e − Σ_p f_p`.
- **Cost carryover:** With `d = 0`, `a Σ_p f_p + Σ_e c_e F_e = Σ_e (a + c_e) F_e − a Σ x`. Setting `s_e = u_e − F_e` gives `0 ≤ s_e ≤ u_e − l_e`, `s_e + Σ_{g ≠ e} x_{v,{e,g}} ≤ u_e` (system (3)), and cost `Σ_e (a + c_e) u_e − [Σ_e (a + c_e) s_e + a Σ x]` (equation (4)). Redundant capacities `x_{v,{e,g}} ≤ min(u_e, u_g)` preserve the exact feasible set since `s_e ≥ 0`.
- **Graph `H` properties:** `2m` nodes `(e, v)`. No loops (slack arcs connect `(e, u)` to `(e, v)` with `u ≠ v`; join arcs connect `(e, v)` to `(g, v)` with `e ≠ g`). No parallel arcs (slack arcs keep edge fixed and change vertex; join arcs keep vertex fixed and change edge). Arc count `N = m + Σ_v C(deg v, 2) ≤ m + C(m, 2) = C(n, 2)` because in a tree (simple graph) any two distinct edges share at most one vertex, and `n = m + 1`.
- **Tiny notation polish:** In (2) explicitly write `Σ_{g ∈ E(v)\{e}}` and clarify that `{e, g}` is unordered (counted once in `Σ x`).

---

## 4. Theorem 1, Step 2 (Capacitated b-Matching in Polynomial Time) — **GAP (can fix)**

**The mathematics of every single substep is correct:**
- **Bipartite double cover:** Setting `q(δ(v')) ≤ b(v)`, `q(δ(v'')) ≤ b(v)`, `0 ≤ q_{v'z''}, q_{z'v''} ≤ k_{vz}`, weight `w_{vz}` gives `y_{vz} = (q_{v'z''} + q_{z'v''})/2 ∈ P` with `2y ∈ Z^A`. Any `y* ∈ P` yields a feasible fractional bipartite solution `q*_{v'z''} = q*_{z'v''} = y*_{vz}` of weight `2w·y*`; by total unimodularity of the bipartite incidence matrix and integrality of `b, k`, an integral optimum `q` matches the LP optimum, so `y` is optimal over `P`.
- **Claim B (proximity `|z_a − y_a| ≤ N`):** Verified line by line:
  - Finite nonempty feasible set (`0 ∈ P ∩ Z^A`, finite `k`), so minimum-`ℓ_1`-distance optimal `z` exists.
  - `D = 2(z − y) ∈ Z^A`. Pairing red/blue ends maximally at each node leaves all unpaired ends at each node monochromatic, decomposing the `|D_a|` copies into alternating open/closed trails (no self-pairs since `H` is loopless; no same-arc pairs since copies of one arc share colour).
  - **(i) At most 2 copies of any arc per trail:** If 3 copies appear, two share an orientation `v → z` and the same colour: `P (v→z) R (v→z) S` (with `R ≠ ∅` by alternation, and `|R|` odd so the wrap-around pair `(second v→z, first edge of R)` is red–blue!). Re-pairing at `z` handles all three cases — internal `S ≠ ∅`, open end `S = ∅`, and closed trail (note `P` and `S` cannot both be empty in a closed trail since `v ≠ z`) — preserving red–blue pairing, unpaired count and colours, while increasing the trail count by 1. Contradiction.
  - **(ii) Exchangeability of any trail union `Q`:** Paired ends inside `Q` cancel in `q(δ(v))`, so `q(δ(v))` counts unpaired ends of `Q` at `v` (same sign as `D(δ(v))`, bounded by `|D(δ(v))|`). Coordinatewise `q_a` lies between `0` and `D_a`. Hence both `y + q/2` and `z − q/2` lie coordinatewise and in every node sum between `y` and `z`, so both are in `P`.
  - **(iii) At most `N` trails:** `N + 1` trail vectors mod 2 are linearly dependent in `GF(2)^N`, giving nonempty `Q` with `q ≡ 0 (mod 2)`, hence `q/2 ∈ Z^A`. Since copies of one arc never cancel, `q ≠ 0`. Optimality of `y` gives `w·q ≤ 0`, so `z − q/2 ∈ P ∩ Z^A` has weight `≥ w·z` (optimal) and strictly smaller `ℓ_1` distance to `y` (`Σ|z_a − q_a/2 − y_a| = Σ|z_a − y_a| − ½Σ|q_a|`). Contradiction.
  - Combining (i) and (iii): `|D_a| ≤ 2N`, so `|z_a − y_a| ≤ N`.
- **Window reduction:** For half-integral `y_a`, any integer `z_a` with `|z_a − y_a| ≤ N` satisfies `⌈y_a⌉ − N ≤ z_a ≤ ⌊y_a⌋ + N`. Since `N ≥ 1` (as `m ≥ 1`), `⌈y_a⌉ − y_a ≤ ½ < 1 ≤ N`, so `L_a ≤ y_a` and `L_a ≤ K_a ≤ k_a`, with `K_a − L_a ≤ 2N` and `b'(v) ≤ Σ_{a∋v}(K_a − L_a) ≤ N·(2N) = 2N²`. Nonnegativity `b(v) − L(δ(v)) ≥ 0` follows from `L ≤ y ∈ P`.
- **Edmonds gadget reduction:** Each node `v` gets `b'(v)` copies; each unit `(a, i)` of arc `a = vz` gets nodes `p, q`, edge `pq` of weight `2Z`, and edges `p → v_c`, `q → z_c` of weight `Z + w_a`, with `Z > max(0, max w)`. If a gadget leaves both `p, q` unmatched, adding `pq` gains `2Z > 0`; if it matches only one outside, replacing that edge by `pq` gains `Z − w_a > 0`. Thus every maximum-weight matching either uses `pq` (weight `2Z`) or matches `p` to a copy of `v` and `q` to a copy of `z` (weight `2Z + 2w_a`), since `v ≠ z` (`H` loopless). Total weight is exactly `2Z·(#gadgets) + 2·OPT(z')`, with `O(N²) = O(n⁴)` nodes and `O(N⁴) = O(n⁸)` edges. (Also `b'(v) = 0` or `#gadgets = 0` work cleanly.)
- **Published theorem check:** Maximum-weight capacitated `b`-matching with variable node bounds `y(δ(v)) ≤ b(v)` and capacities `0 ≤ y_a ≤ k_a` is indeed a classical polynomial-time problem (Edmonds, Pulleyblank, Cunningham–Marsh, Anstee; Schrijver *Combinatorial Optimization*, Ch. 31–32). *Source honesty note:* we verified chapter titles/scope via web summaries (`Ch. 31: b-Matchings`, `Ch. 32: Capacitated b-matchings`, Anstee 1987 *IPL*), not by reading Schrijver's book text directly, so we cannot verify exact theorem numbers inside Ch. 31–32.

**Small expositional gaps to fix:**
1. **Rational weights:** `proof.md` allows rational `w_a` and says "integral data" for the bipartite flow, without explicitly saying: multiply all weights `w_a` by the LCM of their denominators (bit length `≤` sum of input denominator bit lengths) to obtain integer weights for min-cost flow and Edmonds' algorithm.
2. **Bipartite flow specification:** Specify the standard `s, t` reduction (add `s → v'` cap `b(v)` cost `0`, `v'' → t` cap `b(v)` cost `0`, bypass `s → t` cap `Σb(v)` cost `0`, supply/demand `Σb(v)`, arc costs `−w_{vz}`) and note a genuinely polynomial-time min-cost flow algorithm (e.g., Tardos 1985 / Orlin 1993 / capacity scaling; note `verify.py` uses `nx.network_simplex`).
3. **Explicit `N ≥ 1` and `L_a ≤ K_a` check:** State that `N ≥ m ≥ 1` implies `L_a ≤ y_a` and `L_a ≤ K_a` (since `⌈y_a⌉ − ⌊y_a⌋ ≤ 1 < 2N` and `y_a ≤ k_a ∈ Z`).
4. **Polynomial bit length of `Z`:** Specify e.g. `Z = 1 + max(0, max w)` (after scaling weights to integers), so bit length is polynomial in input.

---

## 5. Theorem 1, Step 3 (Writing Down the Lines) — **PROVED**

- **Invariant:** Initially each edge `e = uv` contributes line `{e}` of frequency `F_e` (omit if `F_e = 0`). Joins made at previously visited vertices `w ≠ v` concatenate two simple paths sharing only `w`, which never changes the other endpoints or the edges incident to those other endpoints. So when `v` is reached, total frequency of current lines ending at `v` through `e ∈ E(v)` is exactly `F_e`.
- **Feasibility of greedy joins:** Before processing `{e, g}`, earlier pairs at `v` consumed `Σ_{h earlier} x_{v,{e,h}}` frequency from `e`, so by (2) remaining frequency is `≥ x_{v,{e,g}}` (and similarly for `g`).
- **Simple paths:** Removing `v` from a tree disconnects the components containing the other endpoints of `e` and `g`, so joining a line ending at `v` through `e` with one ending at `v` through `g` always produces a simple path (not ending at `v`).
- **Polynomial size and time:** In a tree, a simple path is uniquely determined by its unordered pair of endpoints, so merging identical paths keeps at most `C(n, 2)` distinct lines at all times and at most `n − 1` classes ending at `v` before `v` is processed. Each inner step zeroes either the remaining count for `{e, g}` or a line class ending at `v`, giving at most `C(deg v, 2) + (n − 1)` steps at `v` and `O(n²)` steps overall, with frequencies `≤ max_e u_e` (polynomial bit length after Lemma 0).

---

## 6. Theorem 2 (Support Bound and NP Membership) — **PROVED**

- **Exchange step:** Given feasible plan `f` with `S = supp(f)`, `|S| = s`, if `2^s > (s + 1)^m`, then `σ: 2^S → {0, …, s}^m` (`σ(X)_e = |{p ∈ X : e ∈ p}|`) has a collision `σ(X) = σ(Y)` with `X ≠ Y`. Removing `X ∩ Y` preserves `σ(X) = σ(Y)` with disjoint `X, Y` not both empty. Neither can be empty, since every line covers `≥ 1` edge. Naming `|X| ≥ |Y|` and setting `t = min_{p ∈ X} f_p ≥ 1`, subtracting `t` on `X` and adding `t` on `Y` keeps `f' ≥ 0` integral, leaves all edge loads identical (so feasible), changes total frequency by `t(|Y| − |X|) ≤ 0`, adds no line outside `S`, and deletes at least one line in `X` (`|supp f'| < s`). By (1), `a ≥ 0` and `d ≥ 0` imply cost does not rise. Thus an optimal plan of minimum support satisfies `2^s ≤ (s + 1)^m ⇔ s ≤ m·log₂(s + 1)`.
- **Closed form `s < 2m·log₂(4m)`:** Let `g(s) = s − m·log₂(s + 1)` and `t = 2m·log₂(4m)`.
  - `g'(s) = 1 − m/((s+1)ln 2) > 0` for `s + 1 > m/ln 2 ≈ 1.443m`. Since `m ≥ 1`, `log₂(4m) ≥ 2`, so `t + 1 ≥ 4m + 1 > m/ln 2`, hence `g` is strictly increasing on `[t, ∞)`.
  - At `s = t`: `2^{t/m} = (4m)² = 16m²`. Meanwhile `log₂ m ≤ m − 1` holds for all integers `m ≥ 1` (`m=1: 0≤0`; `m=2: 1≤1`; `m≥3: m ≤ 2^{m−1}` by induction), and `2m + 1 ≤ 3m²` holds for all `m ≥ 1` (equality at `m = 1`). Thus `t + 1 = 2m(2 + log₂ m) + 1 ≤ 2m(m + 1) + 1 = 2m² + 2m + 1 ≤ 5m² < 16m² = 2^{t/m}`, so `g(t) > 0`.
  - Therefore no `s ≥ t` satisfies `g(s) ≤ 0`, giving `s < 2m·log₂(4m)`.
- **Smallest cases:**
  - `m = 1`: `2^s ≤ s + 1 ⇒ s ≤ 1` (exact!); `2m·log₂(4m) = 4.0`.
  - `m = 2`: `2^s ≤ (s + 1)² ⇒ s ≤ 5` (`2^5=32≤36`, `2^6=64>49`); `2m·log₂(4m) = 12.0`.
  - `m = 3`: `2^s ≤ (s + 1)³ ⇒ s ≤ 10` (`2^10=1024≤1331`, `2^11=2048>1728`); `2m·log₂(4m) ≈ 21.51`.
- **Certificate & NP:** If a plan of cost `≤ K` exists, apply Lemma 0 then the exchange until `2^s ≤ (s + 1)^m`. Loads are preserved, so `F_e ≤ Σ_g l_g` and every `f_p ≤ min_{e∈p} F_e ≤ Σ_g l_g`. Listing `< 2m·log₂(4m)` paths (each `≤ n` vertices) and their binary frequencies takes polynomial size. (Minor verifier precision: check `s < 2m·log₂(4m)`, each path is simple with `≥ 1` edge, paths are pairwise distinct up to reversal, frequencies are positive integers, `l_e ≤ F_e ≤ u_e` with `u_e = ∞` handled, and exact rational cost `≤ K`.) Note: combined with ATMOS 2022 Corollary 5 (`d = 0`, planar, `{0,1}` input) and Theorems 7–8 (`d > 0`, paths/stars), NP-completeness indeed follows.

---

## 7. Independent Computational Test — **PROVED**

Executed `out/referee_check.py` and `out/extra_check.py` (completely independent of `verify.py`, using `fractions.Fraction` for exact rational arithmetic, enumerating all non-isomorphic unlabeled trees `n = 2..7` and all non-isomorphic simple graphs `n ≤ 5, 1 ≤ m ≤ 5` from `nx.graph_atlas_g()`, plus `K_4, K_5`):

- **Test 1 (`m = 1`, zero bounds, `u_e = ∞`, rational costs, Lemma 0):** 6 `m = 1` edge cases (all matched closed form and Theorem 1 algorithm via Edmonds gadget) + Lemma 0 checked against an explicit higher-cap MILP on all non-iso trees `n ≤ 5` with `d = 0` and `d > 0`. **PASS.**
- **Test 2 (All 24 non-iso trees, `n = 2..7`, `d = 0`):** 74 instances (interval, `u_e = ∞`, equality, all-zero `l_e`, high `a` triggering fractional LP optima — 19 fractional LP optima observed). Exact match between path MILP and full Theorem 1 pipeline (double cover + window + b-match + Step 3 edge-set reconstruction, checking every reconstructed line is a simple path, `|L| ≤ C(n,2)`, exact cost match). Max observed `|z − y|/N = 0.429 ≤ 1`. **PASS.**
- **Extra Edmonds (`out/extra_check.py`):** 30 trees (`n ≤ 5`, rational costs, 2 fractional LP optima) solved end-to-end via the exact Step 2 Edmonds gadget graph. **PASS.**
- **Test 3 & Extra Claim B (non-bipartite general graphs `H`):** 119 random general graphs (max `|z − y|/N = 0.750`) + 27 specifically fractional-LP non-bipartite graphs (max `|z − y|/N = 0.500`). Zero violations of `|z − y| ≤ N`. **PASS.**
- **Test 4 (80-digit binary bounds):** All 24 non-iso trees `n = 2..7` (note: script print literal erroneously says "25 trees"; `len(all_noniso_trees(7)) == 24`) with `l_e ∈ [10^78, 10^79]`, both interval (valid plan, `IP ≥ LP`) and equality (exact closed-form formula match). **PASS.**
- **Test 5 (Exhaustive small general graphs):** All 32 non-iso graphs with `n ≤ 5, 1 ≤ m ≤ 5` (including disconnected graphs), 3 modes each (96 instances) + 10 instances on `K_4 (m=6)` and `K_5 (m=10)` = 106 exact MILP instances with minimum-support tie-breaking (`d = 0` and `d > 0`, rational costs, `u_e = ∞`). All satisfied `2^s ≤ (s+1)^m`, `s < 2m·log₂(4m)`, and `s ≤ m·log₂(4m)`. Max `s − m` observed was `0` (also `40` extra `K_4` equality trials had max `s_min = 5`). **PASS.**
- **Test 6 (Bound comparison `m = 1..200`):** Verified `2^s ≤ (s+1)^m` vs `m·log₂(4m)` (`arXiv:1712.08923`) vs `2m·log₂(4m)` (`proof.md` Claim 2) and the proof chain `t+1 ≤ 2m(m+1)+1 ≤ 5m² < 16m²`. Key values:
  - `m=1`: `max_s = 1`, `m·log₂(4m) = 2.00`, `2m·log₂(4m) = 4.00`
  - `m=2`: `max_s = 5`, `m·log₂(4m) = 6.00`, `2m·log₂(4m) = 12.00`
  - `m=3`: `max_s = 10`, `m·log₂(4m) = 10.75`, `2m·log₂(4m) = 21.51`
  - `m=4`: `max_s = 16`, `m·log₂(4m) = 16.00`, `2m·log₂(4m) = 32.00`
  - `m=5`: `max_s = 22`, `m·log₂(4m) = 21.61`, `2m·log₂(4m) = 43.22` (first `m` where `arXiv:1712.08923` beats `proof.md`'s implicit `2^s ≤ (s+1)^m` bound!)
  - `m=100`: `max_s = 996`, `m·log₂(4m) = 864.39`, `2m·log₂(4m) = 1728.77`
- **Test 7 & Extra Thm 2:** Confirmed `C_3` (`l=u=(1,1,1), c=0, a=1, d=0`) has path-IP opt `2` vs b-matching formula `0` (tree hypothesis essential); `P_5` shows `d = 10` trades higher edge load for fewer distinct lines (`2` → `1` line); `K_4` has `30 > 29` simple paths and explicit exchange `{p_i1, p_i2} ↔ {p_j1, p_j2}` kept loads unchanged, lowered cost `172 → 171`, and reduced support `4 → 3`. **PASS.**

---

## 8. Prior Work up to 22 December 2026 — **GAP (can fix)**

### Does `arXiv:1712.08923` already imply Claim 2?
**YES — directly, and with a strictly stronger bound.**
Read in full (`out/_refs/adeow2018.pdf`, v1 dated 24 Dec 2017; published *SIAM J. Optim.* 28(3):2152–2157, 2018). **Theorem 1** states that for any feasible standard-form ILP `max{ c^T x : A x = b, x ≥ 0, x ∈ Z^n }` with integral `A ∈ Z^{m×n}` of full row rank `m`, there exists an optimal solution `z*` with
`|supp(z*)| ≤ m + log₂(g⁻¹ √det(AA^T)) ≤ 2m·log₂(2√m ‖A‖_∞)`.

Fix an optimal LPAL plan `f*` (after Lemma 0, so `F*_e ≤ Σ_g l_g`), fix its optimal edge loads `b = F* ∈ Z^m` and its active line set `S = supp(f*)`, let `A ∈ {0, 1}^{m × |S|}` be the edge-line incidence matrix of `S` (drop linearly dependent rows to get full row rank `m' ≤ m`; `‖A‖_∞ = 1` since `m ≥ 1` and every line covers `≥ 1` edge), and set `c = −1 ∈ Z^{|S|}`. Then:
- `Ax = F*, x ≥ 0, x ∈ Z^{|S|}` is feasible (witnessed by `f*|_S`).
- By Theorem 1 of `arXiv:1712.08923`, there exists an optimal solution `z*` (minimizing total frequency `Σ x_p`) with `|supp(z*)| ≤ 2m'·log₂(2√m') ≤ 2m·log₂(2√m) = m·log₂(4m)`.
- `z*` keeps all loads `F*` (feasible, same `Σ c_e F*_e`), satisfies `Σ z*_p ≤ Σ f*_p` (same or lower `a`-cost since `a ≥ 0`), and satisfies `supp(z*) ⊆ S` (same or lower `d`-cost since `d ≥ 0`). So `z*` is optimal for the original LPAL (even with `d > 0`) and has `|supp(z*)| ≤ m·log₂(4m) < 2m·log₂(4m)`.
- Together with the 3-line Lemma 0, `arXiv:1712.08923` (2017/2018) **already established `LPAL ∈ NP`** four years before ATMOS 2022 asked the question! `claim.md` fails to mention `arXiv:1712.08923` (it only cites Eisenbrand–Shmonin 2006). Note: `proof.md`'s proof of Claim 2 remains nice as an elementary, self-contained proof that avoids Bombieri–Vaaler (Siegel's lemma).

### Have either of ATMOS 2022's open questions been answered elsewhere?
- **Sources read in full:**
  - Heinrich, Schiewe, Seebach, *Algorithms and Hardness for Non-Pool-Based Line Planning*, OASIcs ATMOS 2022 (`10.4230/OASIcs.ATMOS.2022.8`, and `arXiv:2205.09580v1`): lists both questions as open (p. 8:15).
  - Heinrich, Schiewe, Seebach, *Non-Pool-Based Line Planning on Graphs of Bounded Treewidth*, OASIcs ATMOS 2023 (`10.4230/OASIcs.ATMOS.2023.4`): p. 4:2 still says "it is unknown whether (LPAL) is even contained in NP". Gives FPT algorithm parameterized by treewidth, max degree, and `f^max`.
  - Schmidt & Schöbel, *Planning and Optimizing Transit Lines*, `arXiv:2405.10074` (2024): cites Heinrich et al. (2022, 2023) in passing (p. 336 area); does not answer either open question.
  - Jiang, Averbakh, Samaranayake (`arXiv:2311.03327`, 2023) and Hansen, Hoogervorst, Nielsen, Lusby (`arXiv:2604.18013`, 2026): cite ATMOS 2022 only as background; do not answer either question.
  - Torres, Torres, Borndörfer, Pfetsch, *Line Planning on Paths and Tree Networks with Applications to the Quito Trolebús System*, OASIcs ATMOS 2008 (`10.4230/OASIcs.ATMOS.2008.1583`): contains Propositions 1–6 (NOT Proposition 7). **Proposition 3** proves DCM on trees is NP-hard even for closed feeder lines, homogeneous fleet `|M| = 1`, and zero fixed costs (reduction from 3DM).
- **Sources seen only via abstract/search summary (NOT read in full):**
  - Bachtler, Heinrich, Schiewe, Seebach (2025), *Non-pool-based line planning: A practical analysis of the FPT algorithm tw-lines*, *Transportation Research Procedia* 86:290–297: summary describes practical evaluation of `tw-lines`; no mention of answering either open question.
  - Bussieck (1998), *Optimal Lines in Public Transport* (PhD thesis, TU Braunschweig): summary confirms `b`-matching formulation for star networks (ATMOS 2022 cites Bussieck, Kreuzer, Zimmermann 1997 *EJOR* instead).
  - Eisenbrand & Shmonin (2006), *Carathéodory bounds for integer cones*, *OR Letters* 34(5):564–568: summary/secondary citation in `arXiv:1712.08923` confirms Theorem 1 gives feasibility support bound `2m·log₂(4m‖A‖_∞)` (does not avoid putting `c` into `A` without the modification in `proof.md` or `arXiv:1712.08923`).
  - Torres, Torres, Borndörfer, Pfetsch, ZIB-Report 08-52 / *ITOR* 18(4):455–472 (2011): full PDF could not be retrieved; search snippets from `gwdg.de` list **Proposition 7** as a *polynomial-time* result on subdivided stars for 2-NB-paths and Proposition 9 as NP-hardness on trees — conflicting with `proof.md`'s "Proposition 7" citation. Fix the citation (e.g., cite ATMOS 2008 Proposition 3 with exact assumptions, or verify the ITOR 2011 proposition number from the full PDF).
  - Schrijver (2003), *Combinatorial Optimization*, Ch. 31–32 & Anstee (1987) *IPL*: summaries confirm chapter titles (`b`-matchings, capacitated `b`-matchings) and polynomial-time solvability; full texts not read.
  - OpenAlex API returned HTTP 429 after returning `cited_by_count: 7` for `OASIcs.ATMOS.2022.8`; Semantic Scholar returned 5 citing works (all checked above). DBLP API returned empty responses.
- **Conclusion on Claim 1 (trees, `d = 0`, poly in binary input):** No earlier answer was found up to 2026-12-22 (with the above API limitations noted).

---

## 9. Every Sentence of `claim.md` — **GAP (can fix)**

| Sentence in `claim.md` | Verdict | Notes |
|---|---|---|
| "Line planning on all lines (LPAL): choose simple paths ("lines") and integer frequencies in a transit network so that each edge's total frequency lies between given lower and upper bounds, at minimum cost." | **PROVED** | Matches ATMOS 2022; minor precision: positive integer frequencies (`f_p ≥ 1`, empty plan if all `l_e = 0`). |
| "Costs are nonnegative: per edge covered, per run of a line, optionally a fixed cost per distinct line." | **PROVED** | Matches `c_e, a, d ≥ 0`. |
| "Numbers are binary." | **PROVED** | Matches `proof.md` (binary rational costs, binary integer bounds, `u_e = ∞` allowed; clarify `K` rational in decision problem). |
| "1. On trees without the fixed cost per distinct line, an optimal plan can be computed in time polynomial in the input length." | **PROVED** | True and proved (minor expositional fixes in Step 2: clear rational denominators, explicit `s–t` min-cost flow reduction). |
| "2. On every graph with m ≥ 1 edges, with or without that fixed cost, some optimal plan uses fewer than 2m·log₂(4m) distinct lines." | **PROVED** | True and proved (and strictly implied by `arXiv:1712.08923` with bound `m·log₂(4m)`). |
| "So the decision version is in NP." | **PROVED** | True (assuming `0 ≤ l_e ≤ u_e` or trivially rejecting invalid bounds and `K < 0`). |
| "Full proofs." | **GAP (can fix)** | Minor expositional omissions noted in §1 and §4 (rational scaling, `s–t` flow bypass, `l_e > u_e` / `m = 0`). |
| "For claim 1, joining line ends at stations becomes a capacitated b-matching." | **PROVED** | Exact bijection in Claim A. |
| "Code matched an integer program over all paths on 540 random trees (at most 8 edges)." | **PROVED** | Matches `run.log` / `verify.py`: T1 (400, `n ≤ 9` ⇒ `≤ 8` edges) + T3 (60) + T5 (80) = 540 compared to `oracle_paths` (T4's 40 interval trees check LP gap only). |
| "Heinrich, Schiewe and Seebach (2022) gave an algorithm for trees polynomial in the frequency bound b, O(n·b³), and a polynomial one when lower and upper bounds coincide." | **GAP (can fix)** | ATMOS 2022 Theorem 12 gives **`O(n·b³)` for the minimal cost**, and **`O(n³·b³)` for an optimal line concept**. Fix to distinguish cost vs line concept. |
| "They listed both questions as open." | **PROVED** | Verified verbatim in ATMOS 2022 Section 7, p. 8:15. |
| "Bussieck (1998) used b-matching for star networks." | **PROVED** | Consistent with secondary summaries (thesis not read in full; ATMOS 2022 cites Bussieck–Kreuzer–Zimmermann 1997). |
| "Claim 2 adapts the Eisenbrand–Shmonin (2006) counting argument." | **PROVED** | True (pigeonhole mod/count exchange). |
| "A limited search found no earlier answer to either question." | **GAP (can fix)** | Claim 2 (`LPAL ∈ NP`) is **already implied** by Lemma 0 + `arXiv:1712.08923` Theorem 1 (2017/2018), giving `≤ m·log₂(4m)`. Add this citation. |
| "Claim 1 needs all paths to be allowed: with a prescribed list of lines, trees are already NP-hard (Torres et al.)." | **GAP (can fix)** | True in Torres et al. ATMOS 2008 **Proposition 3** (closed feeder lines, `|M| = 1`, zero fixed costs, DCM), but `proof.md`'s "Proposition 7" citation does not match ATMOS 2008 and needs correction/verification. |
| "With the fixed cost, paths and stars are NP-hard." | **PROVED** | Verified in ATMOS 2022 Theorems 7 and 8 (even for `f^min = f^max` or `f^max = ∞`). |
| "No practical speed is claimed." | **PROVED** | Appropriate (`O(n⁴)` nodes, `O(n⁸)` edges in the Step 2 gadget graph). |

---

## Commands Run & Artifacts

- `out/referee_check.py`: Tests 1–7 (`m = 1`, Lemma 0, all 24 non-iso trees `n = 2..7`, Edmonds gadget, 119 non-bipartite Claim B checks, 80-digit bounds, all 32 non-iso graphs `n ≤ 5, 1 ≤ m ≤ 5` + `K_4, K_5`, bound table `m = 1..200`, `C_3`/`P_5` counter-checks). Exit 0 in 15.9s.
- `out/extra_check.py`: 30 extra Edmonds gadget runs (`n ≤ 5`), 27 fractional-LP Claim B checks, explicit `K_4` exchange step (`30 > 29` simple paths), `K_4` `s_min` search. Exit 0.
- Primary sources saved under `out/_refs/`: `atmos2022.pdf`, `hss2022.pdf`, `atmos2023.pdf`, `adeow2018.pdf`, `schmidt_schobel_2024.pdf`, `torres2008.pdf`, `jiang2023.pdf`, `hansen2026.pdf`.
