> **What this is.** The report of Gemini Neon, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee Report: `proof_q8`

**Target:** `claim.md`, `proof.md`, `verify.py`, `cv_certificates.json` in ``.

## Summary of Verdicts

| Item | Topic | Verdict |
|---|---|---|
| 1 | Section 1: Reduction from fold counts to uniform $p$-values | **PROVED** |
| 2 | Section 2: Pairwise conditional i.i.d. structure & assumptions | **PROVED** |
| 3 | Section 3: Dual lemma | **PROVED** |
| 4 | Section 4: Closed-form certificate for all $K \ge 3$ | **PROVED** |
| 5 | Section 5: Finite integer certificates ($K = 3, 5$) | **PROVED** |
| 6 | Asymptotic limit, uniformity over $(P, A)$, and finite-sample $m$ | **PROVED** |
| 7 | Adversarial $K = 3$ attempt & $K = 2$ ($3/2$) consistency | **PROVED** |
| 8 | Line-by-line check of `claim.md` & prior work through Dec 2026 | **PROVED** |

---

## Detailed Verification

### 1. Section 1: Reduction from fold counts to uniform $p$-values — **PROVED**
- **Definitions & CV+ $\implies$ cross-conformal:** With $n = Km$, $N_k = \#\{i \in S_k : R_i \ge R^{(k)}\}$, cross-conformal misses iff $(1 + \sum_k N_k)/(n+1) \le \alpha$, i.e., $\sum_k N_k \le \alpha(n+1) - 1$. For CV+, if $Y$ exceeds the $\lceil (1-\alpha)(n+1)\rceil$-th smallest of $\mu_{T_{k(i)}}(X) + R_i$, then $R^{(k(i))} \ge Y - \mu_{T_{k(i)}}(X) > R_i$ for at least $\lceil (1-\alpha)(n+1)\rceil$ indices $i$. If $Y$ is below the $\lfloor \alpha(n+1)\rfloor$-th smallest of $\mu_{T_{k(i)}}(X) - R_i$, at most $\lfloor \alpha(n+1)\rfloor - 1$ indices have $\mu_{T_{k(i)}}(X) - R_i \le Y$, leaving at least $n + 1 - \lfloor \alpha(n+1)\rfloor = \lceil (1-\alpha)(n+1)\rceil$ indices with $R^{(k(i))} > R_i$. In both cases $\sum_k N_k \le n - \lceil (1-\alpha)(n+1)\rceil \le \alpha(n+1) - 1$. (For $\alpha(n+1) < 1$, neither method can miss.)
- **DKW–Massart with ties:** Conditioning on $T_k$, the scores $\{R_i : i \in S_k\}$ are $m$ i.i.d. draws from the law of $R' = A(T_k)(Z')$, independent of $Z$. Applying DKW–Massart to $Y_i = -R_i$ gives $P(\sup_r (P(R' \ge r \mid T_k) - N_k(r)/m) > \varepsilon \mid T_k) \le 2e^{-2m\varepsilon^2}$ for *every* distribution (including atoms/ties, since Massart 1990 holds for arbitrary CDFs; even the one-sided bound $e^{-2m\varepsilon^2}$ holds, so $2e^{-2m\varepsilon^2}$ is valid and conservative). Plugging in $r = R^{(k)}$ on the intersection of the $K$ good events (complement probability $\le 2Ke^{-2m\varepsilon^2}$) and averaging gives
  $$\frac{1}{K}\sum_{k=1}^K P(R' \ge R^{(k)} \mid T_k) \le \frac{\sum_k N_k}{n} + \varepsilon \le \frac{\alpha(n+1)-1}{n} + \varepsilon \le \alpha + \varepsilon = a,$$
  where $(\alpha(n+1)-1)/n = \alpha + (\alpha - 1)/n < \alpha$ uses $\alpha < 1$.
- **Shared randomization $U$ & exact uniformity:** Let $U \sim \mathrm{Unif}[0,1]$ be independent of $(Z_1,\dots,Z_n, Z)$, shared across all folds, and $p_k = P(R' > R^{(k)} \mid T_k) + U \cdot P(R' = R^{(k)} \mid T_k)$. Since $U \in [0,1]$, $p_k \le P(R' \ge R^{(k)} \mid T_k)$. Letting $F(r) = P(R' \le r \mid T_k)$, we have $p_k = 1 - [F(R^{(k)}-) + (1-U)(F(R^{(k)}) - F(R^{(k)}-))]$, which is exactly $\mathrm{Unif}[0,1]$ given $T_k$ (and hence unconditionally) by the randomized probability integral transform for arbitrary distributions with or without atoms.

### 2. Section 2: Pairwise conditional i.i.d. structure — **PROVED**
- Writing $p_k = h(Z, U; T_k)$, for fixed $i \ne j$ and $G = (Z, U, V)$ where $V = \bigcup_{r \notin \{i,j\}} S_r$, we have $p_i = h(Z, U; S_j \cup V)$ and $p_j = h(Z, U; S_i \cup V)$.
- **Where assumptions are used:**
  - *i.i.d. data:* ensures $S_i$ and $S_j$ are independent and identically distributed given $G = (Z, U, V)$ (and is also used in DKW in Section 1). General finite-sample exchangeability breaks conditional independence of $S_i, S_j$ given $G$.
  - *Order-invariance (symmetry) of $A$:* ensures $h(Z, U; T_k)$ depends only on the multiset $T_k$, so placing $S_j$ in fold slot $j$ vs. $S_i$ in fold slot $i$ applies the *same* measurable function to $S_j$ and $S_i$ given $G$.
  - *Equal fold sizes ($|S_i| = |S_j| = m$):* ensures $S_i$ and $S_j$ have the same distribution (identical sample size $m$) given $G$.
- Hence $p_i, p_j$ are i.i.d. given $G$, so $E[f(p_i)f(p_j)] = E[(E[f(p_i) \mid G])^2] \ge 0$ for every bounded measurable $f$.
- **Randomized algorithms:** As stated in Section 0, $A$ is a deterministic map $T \mapsto A(T)(\cdot)$, so randomized algorithms are not explicitly covered in the text. However, the proof extends immediately to randomized symmetric algorithms with either (i) i.i.d. per-fold random seeds $\xi_k$ independent of the data (since $(S_j, \xi_i)$ and $(S_i, \xi_j)$ remain i.i.d. given $G$), or (ii) a single shared independent seed $\xi$ (include $\xi$ in $G$). Adversarially or non-exchangeably coupled fold randomness is not covered.

### 3. Section 3: Dual lemma — **PROVED**
- For $a = \alpha + \varepsilon > 0$, put $x_k = p_k / a \ge 0$. Then $\frac{1}{K}\sum_k p_k \le a \iff \sum_k x_k \le K$.
- Taking expectations of (3.1) for bounded measurable $f$ and integrable $w \ge 0$: the $\lambda$-term has expectation $\lambda \sum_{i \ne j} E[f(p_i/a)f(p_j/a)] \ge 0$ by (2.1) and $\lambda \ge 0$, while $E[w(p_k/a)] = \int_0^1 w(u/a)\,du = a\int_0^{1/a} w(x)\,dx \le a \int_0^\infty w(x)\,dx$ using $p_k \sim \mathrm{Unif}[0,1]$ and $w \ge 0$.

### 4. Section 4: Closed-form certificate for every $K \ge 3$ — **PROVED**
- With $\kappa = 1/(3K)$, $\lambda = \kappa/K^2$, $\ell = 1/(K-1)$ (valid for all $K \ge 2$), $f$ is continuous at $x = 2$ ($f(2) = -1$), $|f| \le 1$, $f = 0$ on $[2+\ell, \infty)$, and $w \ge \kappa f^2(1 - 1/K) \ge 0$ with compact support $[0, 2+\ell]$.
- Rewriting $\lambda \sum_{i \ne j} f(x_i)f(x_j) = \lambda(\sum f)^2 - \lambda \sum f^2$ and cancelling $-\frac{\kappa}{K^2}\sum f^2$ yields (4.1) identically.
- **Case $\sum x_k > K$:** Cauchy–Schwarz gives $\lambda(\sum f)^2 \le \lambda K \sum f^2 = \frac{1}{K}\sum \kappa f^2 \le \text{RHS}$. This case also covers all points with $x_k \ge 2$ for every $k$ (since then $\sum x_k \ge 2K > K$).
- **Case $\sum x_k \le K$:** Points with $x_k = 2$ lie in $B = \{k : x_k \ge 2\}$, contribute $1$ to $b$, $0$ to $D$, $0$ to $\sum g$, and $-1 = -1 + \min(1, 0)$ to $\sum f$. Steps 1–4 hold verbatim:
  1. $s = \sum_A (1 - x_k) - b \ge D \ge 0$.
  2. $\sum g = \sum_A (2 - x_k) = (K - b) + (s + b) = K + s$, so $\text{RHS} \ge 1 + s/K$.
  3. $\sum f = s + \sum_B \min(1, (x_k-2)/\ell) \in [0, s + D/\ell] \subseteq [0, Ks]$ and $\sum f \le K$.
  4. $(\sum f)^2 \le K^2 s \implies \lambda(\sum f)^2 \le \kappa s = s/(3K) \le s/K$.
- **Integral:** On $[0,2]$ with $e = 2-x \in [0,2]$, $(1-e)^2 \le 1$ gives $\max(e, \kappa(1-e)^2) \le e + (\kappa - e)_+$, integrating to $2 + \kappa^2/2$ (since $\kappa \le 1/6 < 2$). On $[2, 2+\ell]$, $\int \kappa f^2 = \kappa\ell/3$. With $\int f^2 = 2/3 + \ell/3$ and $\ell(K-1) = 1$,
  $$\int_0^\infty w \le 2 + \frac{\kappa^2}{2} + \frac{\kappa\ell}{3} - \frac{\kappa}{K}\left(\frac{2}{3} + \frac{\ell}{3}\right) = 2 + \frac{\kappa^2}{2} - \frac{\kappa}{3K} = 2 - \frac{1}{18K^2}.$$
  Exact numerical integration in `out/referee_check.py` confirms the upper bound is slightly above the exact integral (gap $1.09 \times 10^{-3}$ for $K=3$, $2.57 \times 10^{-4}$ for $K=5$).

### 5. Section 5: Finite certificates ($K = 3$ and $K = 5$) — **PROVED**
- **Cell rounding & cap:** For any $x \ge 0$, define $j(x) = \min(\lfloor d x \rfloor, q) \in \{0, \dots, q\}$, where $q = 288$ ($q/d = 3$) for $K=3$ ($d=96$) and $q = 192$ ($q/d = 3$) for $K=5$ ($d=64$). Then $f(x) = F_{j(x)}$, $w(x) = W_{j(x)}$ (with $F_q = W_q = 0$), and $j(x) \le d x$ for every $x \ge 0$. Hence $\sum_{k=1}^K x_k \le K \implies \sum_{k=1}^K j(x_k) \le Kd$, so condition (b) covers every point with $\sum x_k \le K$, and condition (a) ($W_j \ge F_j^2 \ge 0$) covers $\sum x_k > K$ via Cauchy–Schwarz with $\lambda = 1/(K(K-1))$.
- **Independent arbitrary-precision integer check (`out/referee_check.py`):**
  - $K = 3$: 0 violations of (a), $\min(w) = 1 \ge 0$. Exact-sum DP over Python `int` gives max excess $-1840000 / 43200000000 \approx -4.259 \times 10^{-5} \le 0$ (at $\sum j = 288, \sum f = -287$). Direct enumeration of all $688{,}009$ unordered triples $j_1 \le j_2 \le j_3$ with $j_1+j_2+j_3 \le 288$ matches the DP value identically. Integral $= 3599339/1920000 \approx 1.87465573 < 1.8747$.
  - $K = 5$: 0 violations of (a), $\min(w) = 0 \ge 0$. Exact-sum DP over Python `int` gives max excess $-1880000 / 36000000000 \approx -5.222 \times 10^{-5} \le 0$ (at $\sum j = 320, \sum f = 370$). Integral $= 2526867/1280000 \approx 1.97411484 < 1.9742$.
  - Also verified `verify.py` has wide `int64` headroom (max magnitude $\sim 3.3 \times 10^{11} \ll 2^{60}$).

### 6. Limit, uniformity, and finite-sample threshold — **PROVED**
- Because both DKW–Massart ($2Ke^{-2m\varepsilon^2}$) and the dual bound ($c_K(\alpha+\varepsilon)$) hold with no dependence on $P$ or symmetric $A$, taking $\sup_{P,A}$ first gives (0.1) uniformly over all $(P, A)$.
- For any fixed $\alpha \in (0, 1/2)$, taking $\varepsilon = m^{-1/3}$ satisfies $\alpha + \varepsilon \le 1/2$ for all sufficiently large $m$ and yields $\limsup_{m\to\infty} W(m) \le c_K \alpha$ (and for $\alpha = 0$, $W(m) = 0$).
- **Finite-sample threshold (`out/referee_check.py`):** Minimizing $m$ so that $\inf_{\varepsilon > 0} [c_K(\alpha+\varepsilon) + 2K e^{-2m\varepsilon^2}] < 2\alpha$:
  - $\alpha = 0.1$: $K=3$ ($c_3 = 3599339/1920000$) gives $m_{\min} = 113{,}590.4$ ($\approx 114{,}000$, at $\varepsilon \approx 0.006339$); $K=5$ ($c_5 = 2526867/1280000$) gives $3.62 \times 10^6$; $K=10$ (closed-form $3599/1800$) gives $1.12 \times 10^{10}$.
  - $\alpha = 0.2$: $K=3$ gives $2.62 \times 10^4$; $K=5$ gives $8.50 \times 10^5$ (note `proof.md` Section 6 lists `8.8·10⁵`, a minor rounding difference); $K=10$ gives $2.69 \times 10^9$.

### 7. Adversarial $K = 3$ attempt and $K = 2$ ($3/2$) consistency — **PROVED**
- **Adversarial $K = 3$ construction:** To exploit fold-sharing (which breaks full conditional independence while preserving pairwise conditional i.i.d.), we constructed a symmetric XOR fold-sharing algorithm ($s_k = \bigoplus_{r \ne k} b_r$, where $b_r$ is the parity of fold $S_r$, so $s_1 \oplus s_2 \oplus s_3 = 0$), pairing $s_k = 0$ with $f_0(z) = z$ and $s_k = 1$ with $f_1(z) = 1.5\alpha - z$ on $[0, 1.5\alpha]$. At $m = 200, \alpha = 0.1$ ($10{,}000$ Monte Carlo trials), empirical miscoverage is $0.1316 = 1.316\alpha$ (asymptotic value $1.375\alpha$), well below $1.8747\alpha$. No counterexample can exceed $c_3 \alpha$ asymptotically.
- **$K = 2$ ($3/2$) consistency:** The dual method of Section 3 recovers the sharp $3/2$ bound for $K = 2$ exactly: take $\lambda = 1/2$, $f(x) = \frac{1}{2}\mathbf{1}_{[0,1]}(x) - \frac{1}{2}\mathbf{1}_{(1,2]}(x)$, and $w(x) = \frac{5}{4}\mathbf{1}_{[0,1]}(x) + \frac{1}{4}\mathbf{1}_{(1,2]}(x)$. All region pairs satisfy (3.1) with equality on $[0,2]^2$, and $\int_0^\infty w = 5/4 + 1/4 = 3/2$.

### 8. `claim.md` sentence-by-sentence & prior work through Dec 2026 — **PROVED**
- **Zenodo 23789627 verification:** Queried DataCite (`https://api.datacite.org/dois/10.5281/zenodo.23789627`) and Zenodo (`https://zenodo.org/api/records/23789627`) and inspected `Exact_Worst_Case_Coverage.pdf` (Aarush Athikam, Ryan David, Prathin Avula, Ryan Lim, issued 2026-10-16).
  - Exact quotation in Section 6: *"whether the limit is strictly below $2\alpha$ for every fixed $K \ge 3$ is open"* — **matches verbatim**.
  - Lower bounds in Proposition 12 and Table 2: $1.427\alpha$ ($K=3$) and $1.519\alpha$ ($K=5$) for $\alpha \le 1/3$ — **matches**.
  - $K=2$ limit $3\alpha/2$ (Theorem 10) and $K \to \infty$ limit $2\alpha$ (Corollary 13) — **matches**.
- **Prior work up to December 2026:** Searched DataCite (`api.datacite.org`) and arXiv (`export.arxiv.org`) through December 2026 for cross-conformal / CV+ worst-case miscoverage papers; found no prior work answering the fixed-$K \ge 3$ strictly-below-$2\alpha$ question.
- **All other sentences in `claim.md`:** Verified ($K=10$ factor $3599/1800 \approx 1.999444 < 1.99945$; $K=3$ finite-sample threshold $\approx 114{,}000$; Barber et al. 2021 summary; limits).
- **Optional minor wording polish for `claim.md`:** Change "at level $\alpha < 1/2$" to "at level $0 < \alpha < 1/2$" (so "strictly below $2\alpha$" excludes the trivial $\alpha = 0$ boundary), and optionally clarify deterministic (or independent/shared-seed randomized) fitting algorithms.

---

## What Was Run
1. `python verify.py` — passed all checks (`ALL CHECKS PASS`).
2. `python out/referee_check.py` — independent exact arbitrary-precision integer DP and $K=3$ direct enumeration for Section 5, exact integration vs. upper bound for Section 4, finite-sample $m_{\min}$ optimization for Item 6, $K=2$ exact $3/2$ certificate check, and $K=3$ XOR fold-sharing simulation for Item 7.
3. Python `urllib` + `fitz` (PyMuPDF) queries against DataCite API, Zenodo API (`23789627`, PDF inspection in memory), and arXiv API (`export.arxiv.org`) for Item 8.
