> **What this is.** The report of Gemini Neon, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Independent Referee Report — `proof_n13_opus55`

## Summary of Verdicts

| Item | Topic | Verdict |
|---|---|---|
| 1 | Lemmas 1 and 2 (incl. ties and $\|S\|=2$) | **PROVED** (one minor notation typo) |
| 2 | Theorem (greedy cost, OPT bounds, $n=2$) | **PROVED** |
| 3 | Corollary ($n-1$ upper bound) | **PROVED** |
| 4 | Constructions ($d=2,3$; mesh, convexity, H1/H2) | **GAP you can fix** (two errors in `proof.md`, both fixable) |
| 5 | Independent brute-force check for small $n$ | **PROVED** (verified up to $n=6$ by full tree enumeration & tie-heavy test) |
| 6 | `claim.md` audit & Abrahamsen–Halperin comparison | **GAP you can fix** (rule mismatch with Klosowski [75], unbacked Delaunay stats, rounding slip) |
| 7 | Earlier work up to December 2026 | **PROVED** (no prior worst-case bound found for this exact rule; related worked examples documented) |

---

## Item 1 — Lemmas 1 and 2 (including ties and $|S| = 2$)
**Verdict: PROVED** (minor notational typo in Lemma 2 statement).

- **Lemma 1:** Given (H1) ($\beta(\{t^*\}) = \beta(T)$, $A = |\beta(T)| > 0$) and $S \ni t^*$ with $|S| \ge 2$, any bipartition $(X, Y)$ with $t^* \in X$ satisfies $\{t^*\} \subseteq X \subseteq T$, so by monotonicity of axis-parallel bounding boxes $\beta(\{t^*\}) \subseteq \beta(X) \subseteq \beta(T) = \beta(\{t^*\})$, hence $|\beta(X)| = A$. Holds identically for $|S| = 2$ (where $X = \{t^*\}, Y = \{\ell\}$).
- **Lemma 2:** Writing $R = S \setminus \{t^*\}$, every bipartition $(X, Y)$ with $t^* \in X$ has objective $A + |\beta(Y)|$. For any $\ell \in Y$, $\beta(\{\ell\}) \subseteq \beta(Y)$, so $|\beta(Y)| \ge |\beta(\{\ell\})| \ge m := \min_{\ell' \in R} |\beta(\{\ell'\})|$, attained by singletons.
  - **Ties among singletons:** Multiple $\ell \in R$ may achieve $|\beta(\{\ell\})| = m$; Lemma 2 correctly allows any of them, and all tie-breakings peel a single leaf.
  - **Ties with $|Y| \ge 2$:** If $|Y| \ge 2$ and $|\beta(Y)| = m$, then for every $\ell \in Y$, $\beta(\{\ell\}) \subseteq \beta(Y)$ and $|\beta(\{\ell\})| \ge m = |\beta(Y)| > 0$ (positive because nondegenerate $d$-simplices have positive $d$-volume $\le |\beta(\{\ell\})|$). For axis-parallel boxes $\prod_i [a_i,b_i] \subseteq \prod_i [c_i,d_i]$ with equal positive volume, $0 < b_i - a_i \le d_i - c_i$ forces $b_i - a_i = d_i - c_i$ and hence $[a_i,b_i] = [c_i,d_i]$ for all $i$. Thus $\beta(\{\ell\}) = \beta(Y)$ for all $\ell \in Y$, contradicting (H2).
  - **$|S| = 2$:** $R$ is a singleton, so $(S \setminus \{\ell\}, \{\ell\})$ is the only bipartition; Lemma 2 holds trivially.
  - **Minor typo:** Lemma 2 writes `({S\setminus\{\ell\}}, \{\ell\})` with extra braces around `S\setminus\{\ell\}`; should be `(S\setminus\{\ell\}, \{\ell\})`.

**What was run:** `out/independent_check.py` (Section 3) constructed a tie-heavy $n=5$ instance with 4 distinct-box triangles of equal box area $1$ plus $t^*$; all $4!$ greedy tie-breakings peeled single leaves and produced the exact predicted cost.

---

## Item 2 — The Theorem (greedy cost, OPT bounds, $n = 2$)
**Verdict: PROVED.**

- **Greedy cost:** Starting from $T \ni t^*$, induction using Lemma 2 produces a chain of $n-1$ internal nodes, each containing $t^*$ and hence of box volume $A$ (Lemma 1). Since $n \ge 2$, the $n-1$ internal nodes and $n$ leaves are disjoint, giving $\text{cost}(G) = (n-1)A + \sum_{\ell \in T} |\beta(\{\ell\})| \ge (n-1)A + |\beta(\{t^*\})| = nA$.
- **Lower bound on OPT:** For $n \ge 2$, the root ($T$) and the leaf $\{t^*\}$ are distinct nodes, each of volume $A$, so $\text{OPT} \ge 2A$.
- **Upper bound on OPT:** Splitting the root into $\{t^*\}$ and $C = T \setminus \{t^*\}$ (with $|C| = n-1 \ge 1$) and organizing $C$ by any full binary tree (which has $2(n-1)-1 = 2n-3$ nodes, each contained in $\beta(C)$ of volume $V_C$) yields $\text{OPT} \le 2A + (2n-3)V_C$.
- **Ratio:** Dividing $\text{cost}(G) \ge nA$ by $0 < \text{OPT} \le 2A + (2n-3)V_C$ gives $\text{cost}(G)/\text{OPT} \ge nA / (2A + (2n-3)V_C)$.
- **$n = 2$:** There is a unique full binary tree on $\{t^*, \ell\}$, with cost $2A + V_C$. All formulas match: $\text{cost}(G) = 2A + V_C \ge 2A$, $2A \le \text{OPT} = 2A + V_C \le 2A + (4-3)V_C$, and $\text{cost}(G)/\text{OPT} = 1 \ge (1-\varepsilon)(2/2)$ for every $\varepsilon > 0$.

---

## Item 3 — The Corollary ($n - 1$)
**Verdict: PROVED.**

- Any full binary tree $H$ on $n \ge 2$ leaves has $n-1$ internal nodes, each with box $\subseteq \beta(T)$ and hence volume $\le A$. With $L = \sum_{\ell \in T} |\beta(\{\ell\})|$, $\text{cost}(H) \le (n-1)A + L$.
- Because $n \ge 2$, the root is distinct from all $n$ leaves, so $\text{OPT} \ge A + L > 0$.
- Since $n - 1 \ge 1$ and $L > 0$, $(n-1)A + L \le (n-1)(A + L)$, giving $\text{cost}(H)/\text{OPT} \le n - 1$.
- Together with the theorem and fixed construction below, the worst-case ratio lies in $[n/2, n-1]$ (hence also in $[n/2 - o(1), n-1]$ as written).

---

## Item 4 — Constructions for $d = 2$ and $d = 3$
**Verdict: GAP you can fix** (two concrete errors in `proof.md`, both easily repaired without changing the construction for $W \ge \max(k,2)$).

### Verified properties (for all $k \ge 1, W \ge k$)
- **Valid, nondegenerate mesh & edge-to-edge / face-to-face:**
  - $d=2$: $\det(s_j-u, s_{j+1}-u) = 1 > 0$; $\det(s_k-u, a-u) = W(k+1)-k > 0$. For $i < j$, the line $x + (i+1)y = i+1$ separates $T_i$ from $T_j$ (and $t^*$), meeting them in the shared edge $[u, s_{i+1}]$ if $j = i+1$ or only $\{u\}$ if $j > i+1$.
  - $d=3$: $6\text{vol}(T_j) = 1 > 0$; $6\text{vol}(t^*) = W(2k+1)-k > 0$. For $i < j$, the plane $x + (i+1)(y+z) = i+1$ separates $T_i$ from $T_j$ (and $t^*$), meeting them in the shared facet $\triangle(u,w,s_{i+1})$ if $j = i+1$ or only the shared edge $[u,w]$ if $j > i+1$.
- **Convexity of $P$ (including $k = 1$ and $W = k$):**
  - $d=2$: The quadrilateral $(0,0)\to(k,0)\to(W,W)\to(0,1)$ has consecutive edge cross products $kW$, $W(k+1)-k$, $W$, $k$, all strictly positive for $W \ge k \ge 1$.
  - $d=3$: The segment $[0, a]$ meets the plane $x/k + y + z = 1$ at $t = \frac{k}{W(2k+1)} \in (0,1)$, yielding $p = \frac{k}{2k+1}(1,1,1)$ with barycentric coordinates $\frac{1}{2k+1}(1,k,k) > 0$ in $\triangle(s_k, u, w)$, with $0$ and $a$ on strictly opposite sides. Thus $P = \text{corner} \cup t^* = \text{conv}\{0, k e_1, e_2, e_3, a\}$ is a strictly convex triangular bipyramid for all $W \ge k \ge 1$.
- **Extra vertices only on one edge:** For $k=1$, none. For $k \ge 2$, $s_1, \dots, s_{k-1}$ lie strictly in the interior of the exposed edge $[0, s_k]$ (supported by $y=0$ in $d=2$ and $y+z=0$ in $d=3$).
- **(H1) and $V_C$:** $\beta(t^*) = [0, W]^d = \beta(T)$ and $V_C = |[0,k]\times[0,1]^{d-1}| = k$ hold for all $W \ge k \ge 1$.

### Two gaps found in `proof.md` and their fixes
1. **Wrong bounding-box formula for $T_j$:** `proof.md` states $\beta(T_j) = [j, j+1] \times [0,1]$ ($d=2$) and $\beta(T_j) = [j, j+1] \times [0,1] \times [0,1]$ ($d=3$). This is **false for every $j \ge 1$** because vertex $u = (0,1)$ (and $w = (0,0,1)$) has $x = 0$. The actual bounding box is $\beta(T_j) = [0, j+1] \times [0,1]^{d-1}$ (volume $j+1$, not $1$).
   - **Fix:** Replace $[j, j+1]$ with $[0, j+1]$ in both dimensions. The boxes remain pairwise distinct (since $\max x = j+1$ distinguishes $j = 0, \dots, k-1$), and $V_C = k$ is unchanged, so the theorem's bound is unaffected.
2. **(H2) fails at $k = 1, W = k = 1$:** `proof.md` allows $k \ge 1$ and $W \ge k$ (and in $d=3$ omits checking $\beta(T_j) \neq \beta(t^*)$). At $k = 1, W = 1$, $\beta(T_0) = [0,1]^d = \beta(t^*)$, violating (H2) in both $d=2$ and $d=3$ (missed by `verify.py`, which only tested $W \ge k+1$ for $k=1$).
   - **Fix:** Require $W \ge \max(k, 2)$ (or $W > k$). Then $\max y(\beta(t^*)) = W \ge 2 > 1 = \max y(\beta(T_j))$, so $\beta(t^*) \neq \beta(T_j)$ for all $j$, and (H2) holds for all $k \ge 1$.

**What was run:** `out/independent_check.py` (Section 1) checked all $d \in \{2,3\}$, $k \in \{1..6\}$, $W \in \{k, k+1, 2k+1\}$ in exact rationals; it confirmed both the (H2) failure at $(k,W)=(1,1)$ and the $\beta(T_j)$ formula mismatch for $j \ge 1$.

---

## Item 5 — Independent Brute-Force Check for Small $n$
**Verdict: PROVED.**

**What was run:** Wrote and ran `out/independent_check.py` from scratch (no code shared with `verify.py`), using exact `fractions.Fraction` arithmetic:
- **Direct enumeration of all $(2n-3)!!$ unordered labeled full binary trees** (independent of subset DP) for $d \in \{2,3\}$, $k \in \{1..5\}$ ($n = 2..6$, up to $945$ trees per instance), $W \in \{k, k+1, 10k\}$.
- **Recursive all-tie-breaking greedy** confirming single-leaf peeling, exact match to $(n-1)A + \sum_\ell |\beta(\{\ell\})|$, OPT sandwich $2A \le \text{OPT} \le 2A + (2n-3)V_C$, and the corollary upper bound $\max_H \text{cost}(H)/\text{OPT} \le n-1$ over every enumerated tree.
- **Tie-heavy test ($n=5$):** verified all $4!$ tie-breakings when 4 leaves have equal box area $1$.
- **Exact large-$n$ evaluation:** at $n=1001$, $d=2, W=10^6$ gives $500.4994997507$; $d=3, W=10^5$ gives $500.4999994998$.

---

## Item 6 — `claim.md` Audit & Comparison with Abrahamsen–Halperin (arXiv:2408.12657)
**Verdict: GAP you can fix.**

### What Abrahamsen & Halperin actually ask and say
From Section 8 (*Compact representation of spatial objects*) of arXiv:2408.12657v2 (published in *Computing in Geometry and Topology*, 5(1):10:1–10:34, Nov 2026, DOI `10.57717/cgt.v5i1.85`):
- **Problem `BoundingVolumeHierarchy`:** Given a polyhedron $P$ and a tetrahedralization $T = T(P)$, can an optimal binary BVH whose leaves are the tetrahedra of $T$ be found in polynomial time, minimizing the sum of axis-aligned bounding-box volumes over all nodes? They also explicitly note the 2D triangulation (total area) variant.
- **What they say about the heuristic:** Citing Klosowski et al. [75] (IEEE TVCG 1998), they write: *"In the paper, the splitting heuristic leading to the fastest queries is the one where we minimize the sum of the volumes of the two children. This results in a hierarchy that is locally optimal, but there may be other hierarchies with a smaller total sum over all nodes."*

### Issues found in `claim.md` and fixes
1. **Rule mismatch with Klosowski et al. [75] ("best in practice"):** Abrahamsen & Halperin's prose summarizes [75] as minimizing the sum of the two children's volumes, and `proof.md` analyzes the literal **unrestricted bipartition** version (which also breaks axis-aligned centroid-sweep min-sum). However, in Klosowski et al. [75] itself, **Min Sum** is an *axis-selection* heuristic paired with a fixed **Mean** or **Median** split point along each axis (and $k$-DOPs). Crucially, allowing *all* bipartitions makes greedy **worse**, not better, on this construction: in `out/independent_check.py` (Section 5, $d=3, n=101, W=10^4$), Klosowski's median-split Min Sum achieves $\text{cost}/A = 8.0$ ($O(\log n)$) and mean-split Min Sum achieves $\text{cost}/A = 2.0$ (optimal!), whereas unrestricted greedy gives $\approx 101$.
   - **Fix:** Clarify in `claim.md` that the $\Omega(n)$ bound applies to the literal unrestricted (and axis-sweep) "minimize children's volume sum" rule described in Abrahamsen–Halperin's text, and note that Klosowski et al.'s practical mean/median-split Min Sum rule is *not* broken by this construction.
2. **Unverified Delaunay numbers in `claim.md`:** Under **Limits**, `claim.md` states *"On random Delaunay triangulations with 4–12 triangles, the median ratio is 1.37 and the largest is 1.97."* Neither `verify.py` nor `proof.md` contains any Delaunay experiment or script producing these numbers.
   - **Fix:** Either add a reproducible script for the Delaunay experiment or remove the unverified numbers.
3. **Rounding slip at $n = 1001$:** `claim.md` says *"the bound at $n = 1001$ ($\ge 500.4995$)"*. In `verify.py`, $d=3, n=1001, W=10^5$ gives $500.4999995 \ge 500.4995$, but $d=2, n=1001, W=10^6$ gives $500.49949975 < 500.4995$ (it only printed `500.4995` due to `"%.4f"` rounding).
   - **Fix:** Specify $d=3, W=10^5$ (or write $\ge 500.4994$ for $d=2, W=10^6$).

---

## Item 7 — Earlier Work up to December 2026
**Verdict: PROVED** (no prior worst-case approximation bound was found for this exact volume-sum BVH rule; `claim.md`'s prior-work sentence is accurate, though closely related worked examples exist in adjacent literatures).

- **BVH / SAH builders:**
  - *Klosowski, Held, Mitchell, Sowizral, Zikan (1998)*, IEEE TVCG 4(1):21–36 — introduces the empirical Min Sum axis-selection heuristic (with mean/median split points) for $k$-DOP BVHs; no worst-case approximation bound.
  - *Stich, Friedrich, Dietrich (2009)*, "Spatial Splits in Bounding Volume Hierarchies" (HPG 2009) — gives the classic worked example of a large diagonal triangle spanning many small triangles, causing massive AABB overlap in object-partitioning SAH BVHs (same geometric mechanism as $t^*$), addressed via spatial splitting/duplication rather than proving an $\Omega(n)$ ratio for volume-sum BVHs.
  - *Aila, Karras, Laine (2013)* (HPG 2013) and *Meister et al. (2021)*, "A Survey on Bounding Volume Hierarchies for Ray Tracing" (CGF 2021) — survey SAH quality metrics and local optimality of greedy top-down builders; no worst-case approximation ratio for greedy SAH/volume-sum is known.
- **R-tree packing and box-trees:**
  - *García, López, Leutenegger (1998)*, "A Greedy Algorithm for Bulk Loading R-trees" (ACM GIS '98) — Top-Down Greedy Split (TGS) bulk-loading minimizing sum of child MBR areas/volumes under balanced fanout; empirical only.
  - *Agarwal et al. (2002)* (DCG) and *Arge, de Berg, Haverkort, Yi (2004/2008)*, "The Priority R-Tree" (SIGMOD 2004 / ACM TALG 2008) — give worked adversarial datasets (long thin rectangles / clusters along a line) where heuristic R-trees (STR, Hilbert, TGS) suffer $\Theta(N/B)$ window-query I/Os vs $O((N/B)^{1-1/d})$ optimal (worst-case query cost, not the sum-of-volumes objective).
- **Hierarchical clustering by greedy top-down splitting:**
  - *Dasgupta (2016)* (STOC 2016) and *Charikar & Chatziafratis (2017)* / *Cohen-Addad et al. (2019)* — show that *sparsest/balanced* top-down cuts achieve $O(\sqrt{\log n})$ approximation for Dasgupta's objective, whereas unnormalized top-down greedy splitting without balance (peeling singletons) yields depth-$\Theta(n)$ caterpillar trees and $\Omega(n)$ blowup on simple worked graphs.
- **2024–2026 search:** Checked arXiv:2408.12657v2 (Aug 2024), its published version in *CGT* 5(1) (Nov 2026), web search, and `https://api.datacite.org/dois` (Dec 2026); no prior published worst-case bound for Problem `BoundingVolumeHierarchy` under the min-children-volume-sum rule was found.
