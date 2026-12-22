> **What this is.** The report of Gemini Neon, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee Report: `proof_u4`

Reviewed `claim.md` and `proof.md` in ``.

## Verdicts by Statement

1. **Setting (fair capped loads and survivor monotonicity): PROVED.**
   - For $w_i > 0$ and $n \ge k+2 > k$, $f_U(L) = \sum_{i \in U} \min(1, L w_i)$ is continuous, equals $0$ at $L=0$, equals $n > k$ for $L \ge 1/\min_i w_i$, and is strictly increasing on $[0, 1/\min_i w_i]$; thus $L > 0$ and $\pi$ exist uniquely.
   - If $\max_i w_i \le \frac{1}{k}\sum_j w_j$, then $L = k/\sum_j w_j$ gives $L w_i \le 1$, so $\pi_i = k w_i / \sum_j w_j$.
   - Removing $x$ leaves $n - 1 \ge k + 1 > k$ nodes with $f_{U-x}(L) = k - \pi_x < k = f_{U-x}(L^x)$, so $L^x > L$ strictly and $\pi^x_i \ge \pi_i$ for all $i \ne x$ (strictly whenever $\pi_i < 1$).
   - Pointwise $|S' \setminus S| - \mathbf{1}[x \in S] \ge 0$, so $e_x \ge 0$, and $\sum_{i \ne x} (\pi^x_i - \pi_i) = \pi_x = P(x \in S)$.

2. **Theorem 1 (general lower bound): PROVED.**
   - $|S' \cap T| - |S \cap T| \le |(S' \setminus S) \cap T| \le |S' \setminus S|$ holds identically.
   - Case split ($x \notin S$; $x \in S, T \subseteq S$; $x \in S, T \not\subseteq S$) yields $\text{rise} \le \text{extra} + \mathbf{1}[x \in S, T \not\subseteq S]$.
   - Summing over $x \notin T$: $\sum_{x \notin T} \mathbf{1}[x \in S, T \not\subseteq S] = \mathbf{1}[T \not\subseteq S]|S \setminus T| = (k-t)\mathbf{1}[T \not\subseteq S] + |T \setminus S|$ (since $|T \setminus S| = 0$ when $T \subseteq S$). Taking expectation gives $(k-t)P(T \not\subseteq S) + M \le (k-t)\min(1, M) + M$ for $t \le k$.
   - Edge cases verified algebraically and numerically: $t = k$ ($k-t = 0$), $t = 1$ ($M = 1-\pi_h \le 1$, penalty $k(1-\pi_h)$), $M > 1$ ($\min(1, M) = 1 < M$ active), and nodes $i \in T$ with $\pi_i = 1$ (valid: $1-\pi_i = 0$, $\pi^x_i - \pi_i = 0$, and $i \in S$ a.s., so including $i$ in $T$ legitimately reduces $(k-t)\min(1,M)$).

3. **Theorem 2 (factor up to $2 - 1/k$): PROVED.**
   - Loads verified: $W = k(m-1) + 1 \ge 2k+1$; before removal $\pi_h = 1 - 1/W < 1$, $\pi_\ell = k/W < 1/2$; after removing light $x$, $W-1 = k(m-1)$, $\pi^x_h = 1$, $\pi^x_\ell = 1/(m-1) \le 1/2$.
   - Theorem 1 with $T = H$ ($t = k-1$, $M = (k-1)/W < 1$) gives $\sum e_x \ge (k-1)(m-2)/W$ and average ratio $\ge 1 + (k-1)(m-2)/(km) \uparrow 2 - 1/k$.
   - Construction is valid for $k \ge 2, m \ge 3$, fair before and after every light removal, and attains $e_x = (k-1)(m-2)/(mW)$ for every light $x$.
   - Verified by exact LP at $m = 3, k \in \{2, 3, 4\}$ and $m = 4, k \in \{2, 3\}$; smallest case $(2,1,1,1), k=2$ has exact extra fraction $1/6$.

4. **Theorem 2' (approximate fairness): GAP you can fix (in the closing remark; main inequality PROVED).**
   - The lower bound $\frac{1}{m}\sum_{x \notin T} e_x \ge (k-1)[(m-2)/(mW) - 2\varepsilon]$ is **PROVED**: Theorem 1's combinatorial derivation does not require exact fairness, $p_h \le (1+\varepsilon)(1-1/W) \implies M \ge (k-1)(1/W-\varepsilon)$, $p^x(T) \ge (k-1)(1-\varepsilon)$, $\min(1, M) \le M$ gives $\sum e_x \ge (m-2)M - m(k-1)\varepsilon \ge (k-1)[(m-2)/W - (2m-2)\varepsilon]$, and $(2m-2)/m < 2$.
   - **Gap**: The closing remark *"any fixed $\varepsilon > 0$ removes it for large $m$"* does not follow solely from the lower bound turning negative.
   - **Fix**: Add the 1-line upper-bound construction: place all $k-1$ heavy nodes and one uniform light node on every item ($p_h = 1$, $p_\ell = 1/m$). For $W - 1 \ge 1/\varepsilon$ and $(k-1)/(km) \le \varepsilon$, all loads before and after any light removal lie within $[1-\varepsilon, 1+\varepsilon]$ of fair, and refilling a lost light with another light incurs $0$ extra movement.

5. **Theorem 3 (one odd node): PROVED.**
   - Lower bound follows from Theorem 1 with $T = \{h\}$ ($t = 1$) and $e_x \ge 0$.
   - Construction is valid for all $k \ge 2, n \ge k+2, r > 0$, including $r < 1$ and $n = k+2$: non-$h$ nodes are never capped since $(k-p)/(n-1) < k/(k+1) < 1$ and $(k-q)/(n-2) < k/k = 1$; available unused nodes are $n - k \ge 2$ (for $h \in S$ or removing $h$) and $n - 1 - k \ge 1$ (for $h \notin S$, Case 1); in Case 2, $(1-p)-c \ge (q-p)-c \iff q \le 1$; exchangeability guarantees fairness after removing any $x \ne h$ or $h$ itself (with $0$ extra on removing $h$).
   - All three ranges of $r$ and boundary points $r = r^*$, $r = (n-2)/(k-1)$, $r = (n-1)/(k-1)$, plus $r^* > 1$ (so $e = 0$ for all $r \le 1$), verified symbolically and by LP. Numerical examples ($n=5,k=3$: $r^* = 1.37228...$, upper $2$, at $r=1.5$: $p=9/11, q=1, e=1/22$, lost $6/11$, ratio $1/12$; $n=16,k=14$: $r^* = 1.07179...$, upper $15/13 \approx 1.15385$) are exact.

6. **Propositions 4 and 5: PROVED (minor completeness/rounding notes).**
   - **Proposition 4 (PROVED):** Replacing a uniform copy by $y$ independently with probability $kw/(W+w) \le 1$ scales each existing node's load to $k w_i/(W+w) \le 1$ and sets $y$'s load to $kw/(W+w)$, with zero extra movement.
   - **Proposition 5 (PROVED):** Lower bound $f \ge 20/19 \approx 1.05263$ and symmetric construction ($p = 16/19$) are verified both algebraically and by exact LP ($f_{\min} = 20/19$). Minor notes: (a) the proof should explicitly note that removing the big node also achieves $0$ extra movement and exact fair loads $2/3$ each by refilling with a uniform unused small node; (b) $20/19$ is $5.263\%$ overload, slightly below the rounded "(5.3%)" parenthetical in Proposition 5 (in `claim.md`, *"allowing 5.3% overload removes the extra movement"* is strictly true since $5.3\% > 5.263\%$).

## 7. Independent LP Verification

Built and ran [`out/verify.py`](verify.py) (exact rational fair loads + `scipy.optimize.linprog` HiGHS over all fair placements $D$ and transitions $S \to S'$). Verified 19 node sets (including 7 non-Theorem-2/3 sets with capped nodes):

| Weights | $k$ | Capped nodes ($\pi_i=1$) | Best $T$ | Thm 1 bound | LP $\min \sum_{x \notin T} e_x$ | LP $\min \sum_{\text{all } x} e_x$ |
|---|---:|---|---|---:|---:|---:|
| `[2,1,1,1]` | 2 | none | `(0,)` | `0.200000` | `0.200000` | `0.200000` |
| `[2,2,1,1,1]` | 3 | none | `(0,1)` | `0.285714` | `0.285714` | `0.285714` |
| `[2,2,2,1,1,1]` | 4 | none | `(0,1,2)` | `0.333333` | `0.333333` | `0.333333` |
| `[1.5,1,1,1,1]` | 3 | none ($q=1$) | `(0,)` | `0.181818` | `0.181818` | `0.181818` |
| `[2.5,1,1,1,1]` | 3 | `[0]` | `(0,)` | `0.000000` | `0.000000` | `0.000000` |
| `[5,2,1,1,1]` | 3 | `[0]` | `(0,1)` | `0.200000` | `0.200000` | `0.200000` |
| `[5,3,2,1,1,1]` | 3 | `[0]` | `(1,)` | `0.071429` | `0.071429` | `0.071429` |
| `[4,3,2,1,1]` | 3 | `[0]` | `(1,)` | `0.142857` | `0.142857` | `0.142857` |
| `[6,4,2,1,1,1]` | 4 | `[0,1]` | `(2,)` | `0.200000` | `0.200000` | `0.200000` |
| `[3,3,1,1,1]` | 3 | `[0,1]` | `(0,)` | `0.000000` | `0.000000` | `0.000000` |

Also verified Theorem 3 across $r \in \{0.5, 1.3, 1.4, 1.5, 2.0, 2.5\}$ at $n=5,k=3$ and $r \in \{2.0, 2.5\}$ at $n=4,k=2$, Theorem 1 edge cases ($M = 9/7 > 1$, $t=k$, capped node in $T$), and Proposition 5 LP ($f_{\min} = 1.052631578947 = 20/19$).

## 8. Audit of `claim.md`

- **Missing/implicit conventions:** (i) Fractional/distributional items (loads are probabilities over $k$-subsets); (ii) $n \ge k+2$ is omitted from the opening paragraph (present in all bullets where needed; at $n = k+1$ extra movement is always $0$); (iii) in *"One odd node: with $n \ge k+2$ nodes, one of relative size $r$"*, it is implicit that the other $n-1$ nodes have equal capacity $1$.
- **Numbers:** All mathematical formulas and figures (`1/6`, `1+(k-1)(m-2)/(km)`, `2-1/k`, `r*`, `1.372 < r < 2`, `5.3%`) are accurate.
- **Unverifiable empirical remark:** *"Our sufficient condition triggered on none of six held-out public Ceph node sets (k=2, 3)"* cannot be checked from files inside `proof_u4/`.
- **Citations:**
  - **Ceph `crush-lean` (2026):** Confirmed directly from `github.com/ceph/crush-lean` (created 2026-11-23; `Crush.Design.exists_proportional_iff` proves proportional placements exist iff no item has $> 1/r$ of the weight for a fixed node set).
  - **SPREAD (SODA 2008):** Confirmed bibliographic details (Mense & Scheideler, SODA 2008, pp. 1135–1144) and scope (adaptive fair redundant placement in dynamic heterogeneous storage); full text is paywalled, so *"using the volume only as a lower bound"* could not be line-verified.
  - **Miranda et al. (2011):** Confirmed (HiPC 2011, extended ACM TOS 2014, Random Slicing evaluation normalizing movement to an optimal baseline); full HiPC 2011 text was not directly fetched to confirm the exact normalization denominator for $k \ge 2$.

## 9. Prior Work Check

Searched web, Crossref, DataCite (`api.datacite.org`), and GitHub (`ceph/crush-lean`); OpenAlex returned HTTP 429. Found no prior paper proving that the lost-copy volume lower bound is unattainable under exact capped capacity-proportional loads with $k \ge 2$ on node removal. Existing works (SPREAD, Redundant Share, Random Slicing, CRUSH/RUSH, `ceph/crush-lean`) address static existence, $O(1)$-competitive or empirical migration, or $k=1$ minimal movement, rather than an exact impossibility gap $> 1$ relative to lost-copy volume. (Full text of Brinkmann et al.'s original Redundant Share paper was likewise inaccessible.)

## What Was Run

- `python out/verify.py` (exact `fractions.Fraction` fair-load solver, monotonicity checks, Theorem 1 bound, `scipy.optimize.linprog` HiGHS LP for 19 node sets, Proposition 5 LP, `sympy` symbolic checks).
- Inline Python check for Theorem 1 edge cases ($M > 1$, $t = k$, capped node inside $T$).
- Web/API checks: `ceph/crush-lean` README and GitHub metadata API, DataCite API, Crossref API, OpenAlex API (HTTP 429), and web search for SPREAD (SODA 2008), Miranda et al. (2011), and Redundant Share.
