> **What this is.** The report of Gemini Helium, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee Report: `proof_s20y`

**Overall summary.** The main mathematical results (Theorem A / A1–A5, Theorem B, and Theorem C) are **PROVED** in all essential respects. No false mathematical statement or reachable error was found in our independent analytical check and independent Python verification scripts (written without reading or reusing `verify.py`). There are a few minor exposition gaps (easily fixed), one prior-art credit omission (`claim.md` omits van Kreveld, Löffler, and Wiratma 2018/2020 on the $\Theta(n)$ local-vs-global gap), and one unverified secondhand literature check (full PDF of Agarwal, Har-Peled, Mustafa, and Wang 2005 was not accessible via search summaries).

All checks ran inside `` using pure Python stdlib (`fractions`, `decimal`, `math`, `random`), < 50 MB RAM, single thread, zero external cost.

---

## Summary of Verdicts

| Part | Topic | Verdict | Notes |
|---|---|---|---|
| 1 | Family ($m=0,1,2$, general $m$), integer vs. scaled coords, $n=m+5$, A1 | **PROVED** | Minor wording gap: `claim.md` omits $m \ge 0$ explicitly (gap starts at $m \ge 1$) and assumes $L_2$. |
| 2 | A2 & A3 exclusions, A4 choice of $t$ and $K$ ($\delta$ near $1$ and $2$) | **PROVED** | Minor exposition gap in A3 (implicit F1 application on $q_0 \to v_1$ and $w \to z_0$, and explicit note that $z_0$ cannot be skipped). |
| 3 | $c$-packedness ($c \le 8.1$, sampled $\approx 6$) and $7$-low-density (A5) | **PROVED** | Holds for all disks (off-curve and arbitrarily small) and under both `len >= r` and `len >= 2r` low-density conventions. Minor gap: formal definitions/citations not stated in `proof.md`. |
| 4a | Theorem B (any $d$, any norm, optimal matching, B1 endpoints, repeats, $>2\varepsilon$ sharpness) | **PROVED** | Minor gap: "subsequence" must mean strictly increasing indices; existence of optimal matching via compactness works (explicit Arzelà–Ascoli note given). Strictness $> 2\varepsilon$ is real: even $\ge 2\varepsilon$ fails (counterexample below). |
| 4b | Theorem C ($2k-1$, $k=1$, boundary vertices $s_j = i$) | **PROVED** | Minor gap: assumes $k \ge 1$ ($n \ge 2$); composition of non-strict reparameterizations through degenerate $e'$ is valid via Fréchet triangle inequality. |
| 5 | Independent exact/carefully-rounded optimiser & witness tests | **PROVED** | 0 counterexamples across all tested dimensions, norms, random polylines, and the family. |
| 6 | Prior work up to December 2026 | **GAP (you cannot fix without full PDFs)** | Verified existence/main results of all 6 cited lines of work. Could not access full PDFs of AHM&W 2005 (to confirm whether $\varepsilon/2$ relates local vs. global $2k-1$) or Abdullahad & Storandt SEA 2026 ("circling one disk" detail). Note: `claim.md` omits van Kreveld et al. 2018/2020 on the $\Theta(n)$ gap. |
| 7 | Every sentence of `claim.md` | **GAP (you can fix it: give the fix)** | Mostly accurate; small phrasing/credit/evidence fixes listed sentence by sentence below. |

---

## Part 1: Family, Coordinates, Vertex Count, and A1 — **PROVED**

- **Coordinates:** With $t = 1/8$, $M = 80$ ($= 10/t$), $h = 1 - t = 7/8$, multiplying the scaled coordinates of `proof.md` by $8$ yields:
  - $q_0 = (0, -640)$, $v_1 = (0, 0)$, $w = (1, -15)$,
  - $z_i = (2 + 640i, 7(-1)^i)$ for $i = 0, \dots, m$,
  - $p = (2 + 640(m+1), 0)$.
  These match `claim.md` identically for every integer $m \ge 0$.
- **Vertex count & monotonicity:** $3 + (m+1) + 1 = m + 5 = n$. Since $0 = x(q_0) = x(v_1) < x(w) < x(z_0) < \dots < x(z_m) < x(p)$, the polyline is weakly $x$-monotone (strictly after $v_1$).
- **Explicit small cases:**
  - $m = 0$ ($n = 5$): $(0,-640), (0,0), (1,-15), (2,7), (642,0)$. Global opt = 3, local opt = $3 = n-2$ (no gap yet at $m=0$).
  - $m = 1$ ($n = 6$): adds $(642,-7)$, ends at $(1282,0)$. Global opt = 3, local opt = $4 = n-2$.
  - $m = 2$ ($n = 7$): adds $(1282,7)$, ends at $(1922,0)$. Global opt = 3, local opt = $5 = n-2$.
- **A1 global matching $(q_0, v_1, p)$:** Verified step by step:
  - $q_0 \to v_1$ matched with $q_0 \to (0,-1)$ (identity up to $(0,-1)$, then $Q$ waits at $(0,-1)$): max distance $1$ (needs $M \ge 1$, true since $M \ge 80$).
  - $v_1 \to w$ matched with $(0,-1)$: $|v_1-(0,-1)| = 1$ and $|w-(0,-1)|^2 = t^2 + (1-t)^2 = 1 - 2t(1-t) < 1$. Convexity gives $\le 1$.
  - $w \to z_0$ matched affinely with $(0,-1) \to (0,0)$: $|z_0|^2 = 4t^2 + (1-t)^2 = 1 - t(2-5t) \le 1$ since $t \le 1/8 < 2/5$. Valid by F1.
  - $z_0 \to z_1$ (or $p$ if $m=0$) with $(0,0) \to (x_1, 0)$ (on $v_1 p$ since $0 < x_1 \le x(p)$): endpoint distances $|z_0| \le 1$ and $h < 1$ (or $0$). Valid by F1.
  - Remaining edges with their vertical projections on the $x$-axis: monotone since $x(z_i)$ strictly increases; distances $\le h < 1$. Valid by F1.
- **Two vertices do not suffice:** For $k=1$, global and local Fréchet distance coincide, so F2 applies directly to $v_1=(0,0)$ and segment $q_0 p$. The point-to-line distance $\frac{MX}{\sqrt{X^2 + (M+y)^2}}$ strictly increases in $X > 0$ (since $M+y > 0$). For $X \ge M$ and $|y| \le h < 1$, it is at least $\frac{M^2}{\sqrt{M^2+(M+1)^2}} = \frac{M}{\sqrt{1+(1+1/M)^2}} \ge M/1.5 > 2$ (for $M \ge 80$, $\sqrt{1+(81/80)^2} \approx 1.423 < 1.5$ and $80/1.5 \approx 53.3 > 2$).
- **What we ran:** Exact `Fraction` check of coordinates, vertex count, monotonicity, A1 endpoint squared distances, and exact $d(v_1, q_0 p)$ for $m \in \{0,1,2,5,10,20\}$ ($d(v_1, q_0 p) = 453.2538, 572.6120, 607.2205$ for $m=0,1,2$), plus Alt–Godau global checks for $m=0,\dots,10$ confirming $Q=(q_0,v_1,p)$ valid at $\varepsilon=8$ and $(q_0,p)$ invalid.

---

## Part 2: A2, A3, and A4 — **PROVED**

Every non-edge shortcut $p_i \to p_j$ ($j \ge i+2$) is accounted for:
- $q_0 \to w$: segment in $y \le -(2-t)$, so $v_1$ at distance $\ge 2-t > 2-8t = \delta$.
- $q_0 \to z_i$ ($i \ge 1$) and $q_0 \to p$: by (1), $v_1$ at distance $> 2 > \delta$.
- $v_1 \to z_0$: segment in $y \ge 0$, so $w$ at distance $\ge 2-t > \delta$.
- $v_1 \to B$ ($B = z_i, i \ge 1$, or $p$): $X \ge M+2t > M$, $|y| \le h < 1$, slope $|s| < 1/M$, line height at $x=t$ is $\ge -t/M$. Using $(1+u)^{-1/2} \ge 1 - u/2$ and $1/M^2 \le t^2/100$, distance $\ge \frac{2-t-t/M}{\sqrt{1+1/M^2}} \ge (2-2t)(1-t^2/200) > 2 - 2t - t^2/100 > 2 - 8t = \delta$ (since $t \le 1/8$).
- $w \to B$ ($B = z_i, i \ge 1$, or $p$): $\Delta x \ge M+t > M$, $1 = 2-t-h \le \Delta y \le 3-2t < 3$, so $0 < s < 3/M$. Line height at $x=2t$ is $\le -(2-t)+3t/M$, gap to $z_0$ is $\ge 3-2t-3t/M$, and distance $\ge (3-2t-3t/M)/\sqrt{1+9/M^2} > 2$ (in fact $> 2.73$).
- $z_a \to B$ ($B = z_{a+k}$ or $p$ with $k = m+1-a \ge 2$): measuring signed height by $(-1)^a$, $z_a$ is at $h$, $z_{a+1}$ at $-h$, $B$ at $\ge -h$ (specifically $h$ for $k=2, B=z_{a+2}$ and $0$ for $k=2, B=p$). At fraction $1/k$, vertical gap $\ge 2h(1-1/k)$, and $\ge \min(2h, 3h/2, 4h/3) = (4/3)h$ for all $k \ge 2$. Slope $|s| \le 2h/(kM) \le 1/M$, yielding (2): $\ge 2h(1-1/k)(1-t^2/200)$ and $\ge (4/3)h(1-t^2/200)$.
- **Remaining non-edge shortcut:** only $q_0 \to z_0$.

- **A3 (local error $1$):** $(4/3)(7/8)(1-1/12800) \approx 1.1666 > 1$. For $q_0 \to z_0$, the point $(x^*, -1+t/2)$ on segment $q_0 z_0$ has $x^* \in [0, 2t]$ (since $-M < -1+t/2 < 1-t$). Its squared distance to $v_1$ is $\le 4t^2 + (1-t/2)^2 = 1-t+17t^2/4 \le 1$ ($t \le 1/8 < 4/17$) and to $w$ is $\le t^2 + (1-t/2)^2 \le 1$.
  - *Minor exposition fix (optional):* state explicitly that F1 covers $q_0 \to v_1$ matched with $q_0 \to (x^*, -1+t/2)$ and $w \to z_0$ matched with $(x^*, -1+t/2) \to z_0$, and that every local simplification must contain $z_0$ (since no edge crosses from $\{q_0,v_1,w\}$ to $\{z_1,\dots,z_m,p\}$). Uniqueness of $(q_0, z_0, z_1, \dots, z_m, p)$ follows immediately (even at $m=0$).

- **A4 (local error $\delta \in [1, 2)$):** Setting $t = (2-\delta)/8 \in (0, 1/8]$ and $K = \lceil 4/(2-\delta)\rceil = \lceil 1/(2t)\rceil \ge 4$, we have $1/K \le 2t$. For $k \ge K$, (2) gives $\ge 2(1-t)(1-2t)(1-t^2/200) = 2(1-3t+2t^2)(1-t^2/200) \ge 2(1-3t+2t^2-t^2/200) > 2-6t > 2-8t = \delta$. By A2, every local simplification at error $\delta$ visits $z_0$ (index $3$), and from there each edge advances index by at most $K-1$, so it uses at least $\lceil(m+1)/(K-1)\rceil \ge (n-4)/(K-1)$ edges (vs. $2$ global edges at $\varepsilon=1$). Note that $K-1 \ge 3 > 0$ for all $\delta \in [1,2)$.

- **What we ran:**
  - Exact `Fraction` point-to-segment verification of ALL non-edge shortcuts (except $q_0 \to z_0$) for `claim.md` ($m \in \{0,1,2,3,5,10,15\}$), plus 50-digit `Decimal` Alt–Godau verification of local invalidity of every excluded shortcut and validity of $q_0 \to z_0$ (also at $t = 1/8, 1/16, 1/100, 1/1000$).
  - Minimum skipped distance (excl. $q_0 \to z_0$): $15.000000$ ($m=0$), $10.499843$ ($m=1,2$), $9.333085$ ($m=5,15$), all $> 8$. Local DP returns exact unique path $[0, 3, 4, \dots, n-1]$ ($n-2$ vertices).
  - Tested A2, A4, and bound (2) for $\delta \in \{1.0, 1.01, 1.25, 1.5, 1.9, 1.98, 1.99, 1.999\}$ (with $m = K+5$ verified for $\delta=1.999, K=4000$: actual skipped distances $1.999750, 1.999250, 1.999500 > 1.999$), plus DP check at $\delta=1.5, m=30, K=8$ giving $8$ local edges ($\ge 4.43$) with $z_0$ in the optimum.

---

## Part 3: $c$-Packedness and Low Density (A5) — **PROVED**

- **$c$-packedness** (Driemel, Har-Peled, Wenk 2012, *DCG*): $\operatorname{len}(P \cap D(x, r)) \le c r$ for every center $x \in \mathbb{R}^2$ and every radius $r > 0$ (including disks centered off the curve and arbitrarily small $r$).
  - Each of the 3 initial segments ($q_0 v_1, v_1 w, w z_0$) has length inside any disk of radius $r$ at most $2r$ (total $\le 6r$).
  - The tail from $z_0$ onward is strictly $x$-monotone with slopes of magnitude $\le 2h/M < 2/M \le 1/40$, so inside any disk (whose $x$-projection has width $2r$) its arc length is $\le 2r\sqrt{1+1/1600} \approx 2.000625r < 2.001r$.
  - Total: $< 8.01r < 8.1r$ for all $m \ge 0$, all $t \in (0, 1/8]$, and all $M \ge 10/t$.
- **Low density** (de Berg et al. 1997/2002; Driemel–Har-Peled–Wenk 2012):
  - `proof.md` uses the **stricter** definition: every disk of radius $r$ meets at most $\phi$ edges of length $\ge r$. This immediately implies $\phi$-low-density under the weaker `length >= 2r` definition as well.
  - Tail edges have consecutive $x$-ranges of width $M$ and length $\le \sqrt{M^2 + 4h^2} \le M\sqrt{1+1/1600} < 1.001M$. Thus any disk hitting a tail edge of length $\ge r$ has $r \le 1.001M$, hence $x$-width $\le 2.002M$. Five tail edges meeting the disk require $x$-width $\ge (4-1)M = 3M > 2.002M$, contradiction. So at most $4$ tail edges meet it (tight: our script hit $4$ at $c=(1282,0), r=640.05$). Adding the 3 initial edges gives at most $7$. (For $r > 1.001M$, zero tail edges qualify, so at most $3 \le 7$.)
  - *Minor gap (exposition):* `proof.md` should cite Driemel–Har-Peled–Wenk (2012) and state both definitions explicitly.
- **Edge lengths (A5):** $|v_1 w| = \sqrt{t^2 + (2-t)^2} = \sqrt{4-4t+2t^2} \in [2-t, 2)$ (since $2t^2 < 4t$ for $0 < t \le 1/8$); $|w z_0| = \sqrt{t^2+(3-2t)^2} > 2$ (since $3-2t \ge 2.75$); all others $\ge M \ge 80$. Exactly one edge has length $\le 2\varepsilon$, and $t \to 0^+$ pushes it arbitrarily close to $2\varepsilon$.
- **What we ran (`independent_verify.py` + `extra_checks.py`):**
  - Exact analytical segment-disk intersection length across systematic 2D grids (on- and off-curve, including near $v_1, w, z_0$, tiny $r \in [10^{-6}, 1]$, and $r$ up to $10^5$), $30{,}000$ random disks, and local coordinate ascent refinement on the `claim.md` polyline ($m=10$):
    - Max refined $c$-packedness: **$c = 5.983675$** at center $(0.6138, -7.5099)$, $r = 7.5000$ (edges $0,1,2$ contributing $14.9497, 14.9983, 14.9296$; edge $3$ excluded). Confirming `claim.md`'s "(sampled: about 6)" and well below $8.1$.
    - Small disks ($r \le 1$): max $c = 5.212453$ at $(0.5, -14.0), r = 1.0$.
    - For $t = 1/1000, M = 10000$: max sampled $c = 5.999997$ (still $< 8.01$).
  - Low-density checks (30,000 random disks + targeted tail/overlap centers): max count for `len >= r` is **$4$** (at $(1282, 0), r = 640.05$); max count for `len >= 2r` is **$3$** (at $(1.0, -7.0), r = 1.0$). All $\le 7$.

---

## Part 4: Theorem B and Theorem C — **PROVED**

### Theorem B (all edges longer than $2\varepsilon$) — **PROVED**
- **Any dimension and any norm:** Only convexity of norm balls (F1 and distance-to-point convexity along segments) and the triangle inequality are used; the proof holds in $(\mathbb{R}^d, \|\cdot\|)$ for any norm and any $d \ge 1$.
- **Existence of optimal matching:** For continuous curves in $(\mathbb{R}^d, \|\cdot\|)$, given reparameterizations $(f_r, g_r)$ achieving $\varepsilon + 1/r$, reparameterizing by constant $L^1$ speed $f_r(\tau) + g_r(\tau) = (n-1+k)\tau$ makes them uniformly Lipschitz on $[0,1]$. By Arzelà–Ascoli a subsequence converges uniformly to continuous, nondecreasing, onto $(f, g)$ achieving $\le \varepsilon$ (equivalently, nested compact convex grid-boundary intervals in the closed free-space diagram). The proof's citation of compactness of closed free space is valid.
- **B1 (endpoints & general $j$):**
  - $j=0$: $s_0 = f(0) = 0 = v_0$, so $|s_0 - v_0| = 0 < 1$.
  - $j=k$: $s_k = f(1) = n-1 = v_k$, so $|s_k - v_k| = 0 < 1$.
  - Smallest $j$ with $s_j \ge v_j + 1$ must satisfy $1 \le j \le k-1$. Then $s_{j-1} < v_{j-1} + 1 \le v_j$ (uses strictly increasing $v_{j-1} < v_j$ — *minor fix*: state explicitly that subsequence indices are strictly increasing $v_0 < v_1 < \dots < v_k$). IVT gives $\tau' < \tau'' \in (\tau_{j-1}, \tau_j]$ with $f(\tau') = v_j$, $f(\tau'') = v_j+1$. Both $x = Q(g(\tau'))$ and $y = Q(g(\tau''))$ lie on $q_{j-1} q_j$ with $y$ between $x$ and $q_j$, so $\|y - q_j\| \le \|x - q_j\| \le \varepsilon$, and triangle inequality gives $\|P(v_j+1) - P(v_j)\| \le 2\varepsilon$, contradiction.
  - Lower bound $s_j > v_j - 1$ follows rigorously by reversing both curves ($\tilde{f}(\tau)=n-1-f(1-\tau)$, $\tilde{g}(\tau)=k-g(1-\tau)$, $\tilde{\tau}_r = 1-\tau_{k-r}$), anchored at $s_k = n-1 = v_k$.
- **Repeated points:** Consecutive repeats give edge length $0 \not> 2\varepsilon$ (excluded by hypothesis). Non-consecutive repeats ($P(a)=P(b), b \ge a+2$) do not affect B1 or B2; Theorem B still holds.
- **B2:** When $v_{j+1} = v_j + 1$, shortcut is an edge of $P$. Otherwise $v_{j+1} \ge v_j + 2$, and B1 yields $\max(s_j, v_j) < v_j+1 \le v_{j+1}-1 < \min(s_{j+1}, v_{j+1})$, so $\tau_j \le \sigma < \sigma' \le \tau_{j+1}$ with $Q \circ g([\sigma, \sigma']) \subseteq q_j q_{j+1}$. Start, middle, and end pieces all stay within $\varepsilon$ and concatenate continuously and monotonically.
- **Sharpness of `"longer than 2ε"`:**
  - For any $\beta < 2$, A5 + A3 give a linear gap with $c < 8.1$ (choose $t = \min(1/8, (2-\beta)/2)$, $M = 10/t$).
  - Moreover, `"longer than 2ε"` **cannot even be weakened to `"≥ 2ε"`**:
    - 1D counterexample ($\varepsilon=1$): $P = (0, 2, 0, 2, 10)$, edge lengths $[2, 2, 2, 8]$, $Q = (0, 2, 10)$ has global $d_F(P,Q) = 1$ but local $d_F(P[1..4], [2,10]) = 2 > 1$.
    - Linear-gap 2D variant ($\varepsilon=1$, setting $t=0, M=80$): $P = (0,-80), (0,0), (0,-2), (80i, (-1)^i)_{i=0}^m, (80(m+1), 0)$ has every edge $\ge 2$, global opt = 3, local opt = $n-2$ (checked for $m=1,2,5,10$).

### Theorem C (factor $2\varepsilon$, at most $2k-1$ edges) — **PROVED**
- **Setup reuse:** The $(f, g, \tau_j, s_j)$ construction in Theorem B does not use the long-edge assumption; note that $\tau_0 < \tau_1 < \dots < \tau_k$ strictly increase because $g(\tau_j)=j$.
- **Boundary vertices ($s_j = i$):** Assigning each $P_i$ ($i < n-1$) to the smallest $j$ with $s_j \le i \le s_{j+1}$ and $P_{n-1}$ to $j = k-1$ is well-defined and monotone nondecreasing ($j_2 < j_1 \implies i_1 \ge s_{j_1} \ge s_{j_2+1} \ge i_2$, contradicting $i_1 < i_2$). If multiple $s_j$ equal $i$, intermediate $j$'s receive no vertices and are skipped.
- **Validity at $2\varepsilon$:** For any non-empty group $j$ with first/last indices $a_j \le b_j$, $s_j \le a_j \le b_j \le s_{j+1}$, so there exist $\tau_j \le \alpha \le \beta \le \tau_{j+1}$ with $f(\alpha)=a_j, f(\beta)=b_j$. The subsegment $e' = Q[g(\alpha)..g(\beta)] \subseteq q_j q_{j+1}$ (possibly a single point if $g(\alpha)=g(\beta)$) satisfies $d_F(P[a_j..b_j], e') \le \varepsilon$ and (by F1) $d_F(P_{a_j} P_{b_j}, e') \le \varepsilon$. By the Fréchet triangle inequality (valid in any norm, including for degenerate single-point $e'$), $d_F(P[a_j..b_j], P_{a_j} P_{b_j}) \le 2\varepsilon$.
- **Edge count & endpoints:** $a_0 = 0$ (since $s_0 = 0$) and $b_{k-1} = n-1$ (by rule). If $r \le k$ groups are non-empty, each contributes $1$ shortcut edge if $a_j < b_j$ (or $0$ if $a_j = b_j$), and there are $r-1 \le k-1$ connecting edges $P_{b_{j_t}} P_{b_{j_t}+1}$ (edges of $P$, error $0$). Total edges $\le r + (r-1) = 2r-1 \le 2k-1$.
- **Case $k = 1$:** Only $j=0$ exists, $a_0 = 0, b_0 = n-1$, yielding $Q' = (P_0, P_{n-1})$ with $1 = 2(1)-1$ edge (error $\le \varepsilon \le 2\varepsilon$). *(Minor fix: state $k \ge 1$ / $n \ge 2$ explicitly.)*
- **Note on norm generality:** Theorem C also holds in $\mathbb{R}^d$ with any norm, matching `claim.md`'s "in any dimension" (and stronger).

---

## Part 5: Independent Optimiser & Random Tests — **PROVED**

In `out/independent_verify.py` we implemented an independent Alt–Godau free-space decision procedure (with witness backtracking) for $L_2, L_1, L_\infty$, exact brute-force enumeration over ALL subsequences for global simplification (eliminating DP bugs), and Imai–Iri DP for local simplification.

- **Theorem B (every globally valid subsequence checked, 1/3 of lines stressed near $2\varepsilon$):**
  - 2D $L_2$: 600 lines, 1,142 global simplifications checked — **0 counterexamples**.
  - 3D $L_2$: 300 lines, 342 checked — **0 counterexamples**.
  - 4D $L_2$: 200 lines, 93 checked — **0 counterexamples**.
  - 2D $L_1$: 300 lines, 729 checked — **0 counterexamples**.
  - 2D $L_\infty$: 300 lines, 759 checked — **0 counterexamples**.
  - 1D $L_2$: 300 lines, 2,123 checked — **0 counterexamples**.
  - Repeated non-consecutive vertices (2D $L_2$, all edges $> 2\varepsilon$): 200 lines — **0 counterexamples**.
  - Boundary `edge length = 2ε` ($P=(0,2,0,2,10), \varepsilon=1, Q=(0,2,10)$): global OK = `True`, local OK = `False`.
- **Theorem C (explicit witness $Q'$ constructed from backtracked matching and verified locally at $2\varepsilon$):**
  - 2D $L_2$: 600 lines (22 with $\text{loc}(\varepsilon) > \text{glob}(\varepsilon)$), 600 witnesses OK (hit $2k-1$ for $k \ge 2$ in 96 cases).
  - 3D $L_2$: 250 lines (2 diffs), 250 witnesses OK (hit $2k-1$: 12x).
  - 2D $L_1$: 250 lines (8 diffs), 250 witnesses OK (hit $2k-1$: 39x).
  - 2D $L_\infty$: 250 lines (13 diffs), 250 witnesses OK (hit $2k-1$: 85x).
  - 1D $L_2$: 300 lines (0 diffs), 300 witnesses OK (hit $2k-1$: 121x).
  - Exact boundary $s_1 = \text{integer}$ ($P=(0,2,0,2,10), Q=(0,2,10), \varepsilon=1 \implies s=[0,3,4]$): $Q'=[0,3,4]$ (2 edges $\le 3$), valid at $2\varepsilon$.
  - $k=1$ case: $Q'=[0,4]$ (1 edge $= 2(1)-1$), valid.
- **Note on `claim.md`'s Evidence line:** Because instructions forbid reusing `verify.py`, we did not read or re-run `verify.py` and cannot independently confirm its reported counts ("integer checks up to $m=60$; optimisers agree up to $m=10$; 12,000 random lines; 165 differences").

---

## Part 6: Prior Work up to December 2026 — **GAP (you cannot fix without full PDFs)**

Web searches were used (no direct PDF download/fetch tool available in this session). Findings from abstracts, publisher pages, and secondary summaries:

1. **Agarwal, Har-Peled, Mustafa, and Wang (2005)**, *"Near-Linear Time Approximation Algorithms for Curve Simplification"* (*Algorithmica* 42(3–4):203–219; prelim. ESA 2002):
   - Computes in near-linear time a simplification with error $< \varepsilon$ and size at most optimal at error $\varepsilon/2$ (monotone curves for Hausdorff, arbitrary curves for Fréchet), discussing local vs. weak Fréchet error measures.
   - **Open verification gap:** Accessible summaries did **not** contain the exact wording of the Fréchet simplification lemma/theorem, so we could not definitively confirm whether AHM&W (2005) already states the factor-2 local-vs-global $2k-1$ bound (Theorem C) or the $>2\varepsilon$ long-edge equivalence (Theorem B). Note that AHM&W's $\varepsilon$ vs. $\varepsilon/2$ guarantee is directly adjacent to Theorem C, so the full PDF must be inspected before claiming Theorem C as novel. (By contrast, A4 shows no bound can hold at any fixed local error $< 2\varepsilon$.)
2. **van de Kerkhof, Kostitsyna, Löffler, Mirzanezhad, and Wenk (arXiv:1809.10269)**, *"Global Curve Simplification"* (prelim. *"On optimal min-# curve simplification problem"*):
   - Classifies 6 global distance measures (3 Hausdorff, 3 Fréchet) under vertex-restricted and unrestricted models. For *unconstrained* (non-vertex-restricted) global Fréchet simplification, gives an $O^*(n^2 \log n \log\log n)$ approximation with error $\le (1+\varepsilon)\delta$ and at most $2m+1$ links. No indication in accessible summaries of Theorem B or vertex-restricted Theorem C.
3. **Bringmann and Chaudhury (SoCG 2019)**, *"Polyline Simplification has Cubic Complexity"*:
   - Unified $O(n^3)$ algorithms for Local-Hausdorff, Local-Fréchet, and Global-Fréchet simplification (improving $O(kn^5)$) plus conditional lower bounds in higher dimensions / general $L_p$ norms ($p \neq 2$). No indication of Theorem B or Theorem C in accessible summaries.
4. **van Kreveld, Löffler, and Wiratma (SoCG 2018 / JoCG 2020)**, *"On Optimal Polyline Simplification using the Hausdorff and Fréchet Distance"*:
   - First polynomial-time algorithm ($O(kn^5)$) for optimal vertex-restricted global Fréchet simplification, and notes a $\Theta(n)$ worst-case gap between optimal global and local simplifications. *(Note: `claim.md` does not cite this paper for the $\Theta(n)$ gap.)*
5. **Gudmundsson, Mirzanezhad, Mohades, and Wenk (IJCGA 2019)**, *"Fast Fréchet Distance Between Curves with Long Edges"*:
   - Fast exact/approximate continuous Fréchet distance algorithms when edges are long relative to the Fréchet distance $\delta$ (not local-vs-global simplification equivalence as far as accessible summaries show).
6. **Abdullahad and Storandt (SEA 2026, LIPIcs Vol. 371)**, *"Global Polyline Simplification Under the Fréchet Distance: Theory and Practice"*:
   - Confirmed: **Theorem 4** proves that for any $n \ge 4$, there exists an $n$-vertex polyline whose optimal local simplification is larger than its optimal global simplification by a factor in $\Theta(n)$, and the paper raises whether $c$-packed or low-density curves close this gap.
   - **Minor verification gap:** The exact phrase "by circling one disk" was not present verbatim in search summaries, so we could not verify that construction description against the PDF text.

---

## Part 7: Sentence-by-Sentence Check of `claim.md` — **GAP (you can fix it: give the fix)**

1. **Title:** `# Local versus global Fréchet simplification of c-packed lines` — **OK.** (Could specify "vertex-restricted" for precision.)
2. **`c-packedness does not keep the two optimal sizes close; no bound depending only on c exists.`** — **PROVED** (Theorem A).
3. **`With error bound 8, take the planar polyline (0,−640), (0,0), (1,−15), then (2+640i, 7·(−1)^i) for i = 0,…,m, then (2+640(m+1), 0).`** — **PROVED**, minor fix: state explicitly "integer $m \ge 0$ (and $m \ge 1$ for a strict gap)" and "under the Euclidean norm".
4. **`It has n = m+5 vertices, is weakly x-monotone, c-packed with c ≤ 8.1 (sampled: about 6) and 7-low-density, for every m.`** — **PROVED** (our refined max $c$ is $5.9837$, matching "about 6"; low-density holds under both `len >= r` and `len >= 2r`).
5. **`The optimal global simplification has 3 vertices, the optimal local one n−2.`** — **PROVED** (A1–A3).
6. **`Two conditions control the gap, in any dimension:`** — **PROVED**, minor fix: add "and any norm" (proved in Theorems B and C), and note item 2 is an error-doubling bound rather than a polyline condition.
7. **`1. If every edge is longer than 2ε, every global simplification is already local. One edge of length at most 2ε already allows the linear gap.`** — **PROVED** (strict inequality `> 2ε` is essential; even `≥ 2ε` fails).
8. **`2. If the global optimum at error ε has k edges, a local simplification at error 2ε has at most 2k−1. For any fixed local error below 2ε, variants with c ≤ 8.1 still have an unbounded gap.`** — **PROVED**, minor fix: clarify "there exists a local simplification at error $2\varepsilon$ with at most $2k-1$ edges" (for $k \ge 1$).
9. **`**Evidence.** Full proof. Integer checks up to m = 60; optimisers agree up to m = 10; no counterexample to statement 1 in 12,000 random lines (165 differences in 12,000 with shorter edges).`** — **Unverified here** (per referee constraint, `verify.py` was not reused or inspected).
10. **`**Closest work.** Abdullahad and Storandt (SEA 2026, Theorem 4) prove a linear gap by circling one disk, which is not c-packed for constant c, and ask whether packedness or low density helps. Agarwal et al. (2005) relate error to size, as reported in later papers.`** — **GAP (you can fix it)**: add citation to van Kreveld, Löffler, and Wiratma (SoCG 2018 / JoCG 2020) for the $\Theta(n)$ local-vs-global gap, and directly check the full PDF of Agarwal et al. (2005) to replace the secondhand "as reported in later papers".
11. **`**Limits.** The family is artificial. Whether the gap is bounded for c well below 6 is not settled.`** — **OK** (honest and accurate; note for the specific `claim.md` family the observed supremum is $\approx 5.984$).

---

## Scripts Created and Run

- `out/independent_verify.py` — exited 0 in 68.95 s. Exact `Fraction`/50-digit `Decimal` checks for Parts 1–2, packedness/low-density grid + 30k random disks + coordinate ascent for Part 3, and independent Alt–Godau + brute-force global / DP local tests for Theorems B & C across 1D/2D/3D/4D and $L_1, L_2, L_\infty$.
- `out/extra_checks.py` — exited 0. 4-edge adversarial $c$-packedness grid/refinement, small-disk ($r \le 1$) scan, overlapping tail+initial low-density checks, exact `≥ 2ε` linear-gap variant ($t=0, M=80$), and $t=1/1000$ packedness check.
- One-line Python check confirming $\delta = 1.999, K = 4000, m = 4005$ tail exclusions ($d > 1.999$).
