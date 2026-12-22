> **What this is.** The report of Gemini Neon, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee Report: Refutation of Conjecture 4.1 of arXiv:2405.12034v2

**Overall verdict:** **PROVED.** Every mathematical claim in `proof.md` and every exact number in `claim.md` is verified by independent reasoning and code, with no unfixed gaps or errors.

---

## 1. Paper Quotations and Model Fidelity (arXiv:2405.12034v2) — **PROVED**

Fetched `https://arxiv.org/html/2405.12034v2` directly and checked Section 2, Section 4, and Section 5:
- **Setting & update rule (Section 2, Eq. (1)):** $m$ shared counters (Spectral Bloom Filter variant, termed CMS-CU in the paper), initialized to $\mathbf{Y}(0)=\mathbf{0}$. On arrival of $r_{t+1}$, $Y_c(t+1) = Y_c(t)+1$ if $c \in \arg\min_{u\in\mathbf{h}(r_{t+1})} Y_u(t)$ and $Y_c(t)$ otherwise. Estimate $\hat{n}_i(t)=\min_{u\in\mathbf{h}(i)} Y_u(t)$, error $e_i(t,\mathbf{r})=\hat{n}_i(t)-n_i(t)$.
- **Assumption 2.1:** $(\mathbf{h}(i))_{i\in\mathcal{I}}$ are i.i.d. uniform over $\binom{\llbracket m\rrbracket}{d}$.
- **Assumption 2.2 & $e^*(t)$:** Stream of pairwise distinct items; $e^*(t)$ is the error of an absent item.
- **Conjecture 4.1 (verbatim):** *"Under Assumption 2.1, for any item $i$ and stream $\mathbf{r}$, the following inequality holds: $\mathbb{E}[e_i(t,\mathbf{r})] \le \mathbb{E}[e^*(t)]$."*
- **Proposition 4.1** ($\mathbb{E}[e_i(t,\mathbf{r})] \le \mathbb{E}[e^*(t,\mathbf{r})]$) and **Theorem 5.1** (asymptotic rate $1/2$ for $d=m-1$) are also accurately cited.

---

## 2. Small Counterexample ($m=9, d=7, r=\texttt{abcdab}, t=6$) — **PROVED**

Independent exact rational enumeration in Python (`fractions.Fraction`):
- Fixed $X_a=\{0,1\}$ by symmetry and summed over all $36^3 = 46{,}656$ triples $(X_b,X_c,X_d)$ with exact averaging over all $36$ absent-item complements $X_Q$:
  $$\mathbb{E}[e_i(6, \texttt{abcdab})] = \frac{68863}{31104} \approx 2.21395962.$$
- Exact sorted-state Markov chain for the all-distinct stream over $t=6$ steps:
  $$\mathbb{E}[e^*(6)] = \frac{66849247}{30233088} \approx 2.21112865.$$
- Excess: $\frac{85589}{30233088} \approx +0.00283097 > 0$. Matches `proof.md` and `claim.md` exactly.

---

## 3. Section 1 ($d = m-1$, $r = \texttt{aabcddeeaabc}$, $m \ge 12$) — **PROVED**

- **Gap process and formula (1):** For $s=1$, the state is either flat at $L$ ($g=0$) or has one counter $c$ at $L$ and $m-1$ counters at $L+g$ ($g\ge 1$). Induction confirms $t = 2L + g$ deterministically at every step, and an absent item reads $L+g$ with probability $1/m$ (when $x_Q=c$) and $L$ otherwise, giving
  $$\mathbb{E}[\text{error at } t] = L + \frac{g}{m} = \frac{t}{2} - \mathbb{E}[g(t)]\left(\frac{1}{2}-\frac{1}{m}\right),$$
  which is strictly decreasing in $\mathbb{E}[g(t)]$ for all $m \ge 3$.
- **$G_r$:** Symbolic summation over all $52$ set partitions of $\{a,b,c,d,e\}$ confirms $g(12)=0$ for all $k\in\{4,5\}$ and yields $G_r = \frac{4(7m^2-6m+2)}{m^4}$. Independently verified against brute-force enumeration of full counter vectors (bypassing the gap abstraction) for all $m = 2, 3, \dots, 10$: exact match for both $\mathbb{E}[g(12)]$ and $\mathbb{E}[e_i(12,r)]$.
- **$G^*$:** Symbolic 12-step birth–death chain gives
  $$G^* = \frac{2}{m}+\frac{2}{m^2}+\frac{4}{m^3}+\frac{8}{m^4}+\frac{16}{m^5}+\frac{32}{m^6}-\frac{200}{m^7}+\frac{260}{m^8}-\frac{140}{m^9}+\frac{28}{m^{10}},$$
  matching `proof.md` term-for-term.
- **Positivity for $m \ge 12$:** $m^{11}(G^* - G_r) = 2m^{10} - 26m^9 + 28m^8 + 16m^6 + 32m^5 - 200m^4 + 260m^3 - 140m^2 + 28m$. Substituting $m = 12+x$ yields the 11 strictly positive coefficients
  $$[2,\, 214,\, 10180,\, 282624,\, 5048080,\, 60190880,\, 479618488,\, 2469003140,\, 7506157828,\, 10632147388,\, 1771947408].$$
  Thus $G_r < G^*$ and $\mathbb{E}[e_i(12,r)] > \mathbb{E}[e^*(12)]$ for every $m \ge 12$ (and $G^* - G_r \le 0$ for $1 \le m \le 11$).

---

## 4. Section 2, Theorem 2 ($1 \le d < m$, round-robin $\texttt{abcdabcd}\dots$) — **PROVED**

- **Part (i) ($\mathbb{E}[e_i(t,r)] \ge (1-15p^2)\lfloor(t-1)/2\rfloor$):**
  - *Probability bound:* Any two of the $\binom{4}{2}=6$ pair-intersection events $\{X_u\cap X_v\neq\emptyset\}$ are independent (directly if disjoint; by conditioning on the shared set if they share one item). Union bound over $\binom{6}{2}=15$ pairs of pairs gives $\mathbb{P}(\ge 2\text{ pairs intersect}) \le 15p^2$.
  - *Deterministic case analysis ($\le 1$ intersecting pair):* All three block transitions (2-step disjoint, 3-step partial overlap, 4-step equal sets) are valid. Checking every case for $t \ge 1$:
    1. Neither $(a,b)$ nor $(c,d)$ intersects (0 intersecting pairs, or only one of $(b,c),(d,a),(a,c),(b,d)$): pairs $(a,b),(c,d)$ repeat from flat at even times, giving $\min_c y_c(t) = \lfloor t/2\rfloor \ge \lfloor(t-1)/2\rfloor$.
    2. Only $(a,b)$ intersects with $X_a\neq X_b$: flat at $t=3$ (level $1$); subsequent pairs $(d,a),(b,c),\dots$ are disjoint, giving $\min = 1+\lfloor(t-3)/2\rfloor = \lfloor(t-1)/2\rfloor$ for $t\ge 3$, while $\lfloor(t-1)/2\rfloor = 0 \le \min$ for $t\in\{1,2\}$.
    3. Only $(c,d)$ intersects with $X_c\neq X_d$: flat at $t=2$ (level $1$) and $t=5$ (level $2$); subsequent pairs $(b,c),(d,a),\dots$ are disjoint, giving $\min = 2+\lfloor(t-5)/2\rfloor = \lfloor(t-1)/2\rfloor$ for $t\ge 5$. For $t=1,2,3,4$, $\min = 0,1,1,1 \ge 0,0,1,1 = \lfloor(t-1)/2\rfloor$ (the text leaves $t=3,4$ implicit, which follows immediately from monotonicity of $\min$ and level $1$ at $t=2$).
    4. Equal sets ($X_a=X_b$ or $X_c=X_d$): the 4-step block gains 2 levels with no parity shift, with minima $L, L, L+1, L+2 \ge \lfloor(t-1)/2\rfloor$ at each offset (for $X_a=X_b$ from $t=0$ with $L=2k$; for $X_c=X_d$ after the disjoint $(a,b)$ block at $t=2$ with $L=1+2k$).
  - Exhaustively verified by simulation across all $1 + 12$ configurations for $t=1,\dots,25$.
- **Part (ii) ($\mathbb{E}[e^*(t)] \le (t+2)/\mu$):**
  - $e^*(t) \le M(t)$. $M$ rises iff $S \subseteq \{c : Y_c = M\}$, leaving $\{c : Y_c = M_{\text{new}}\} = S$ right after the rise. First rise is at $\tau_1=1$.
  - Between rises, $N=1 \iff S_1=S$ (prob $q$). If $N>1$, $\{c : Y_c(\tau+1)=M\} \subseteq S\cup S_1$, so $N=2$ requires $S_2 \subseteq S\cup S_1 \iff X_2 \supseteq X\cap X_1$, whose conditional probability is at most $(1-p) + p(s/m)$. Hence $\mathbb{P}(N\le 2\mid\text{past}) \le q + (1-p) + ps/m$, and for $N'=\min(N,3)$, $\mathbb{E}[N'\mid\text{past}] = 1 + \mathbb{P}(N\ge 2\mid\text{past}) + \mathbb{P}(N\ge 3\mid\text{past}) \ge \mu = 2 + p(1-s/m) - 2q$.
  - $K = M(t) = \inf\{i\ge 1 : N_1+\dots+N_i > t-1\}$ is a bounded stopping time ($K\le t$) with respect to $\mathcal{G}_i = \sigma(\text{stream up to } \tau_{i+1})$. Since $Z_n = \sum_{j=1}^n (N'_j-\mu)$ is a submartingale, Optional Stopping gives $\mu\mathbb{E}[K] \le \mathbb{E}[\sum_{j=1}^K N'_j] \le \sum_{j=1}^{K-1} N_j + 3 \le (t-1)+3 = t+2$. Since $q \le 1/m \le 1/2$, $\mu \ge 1 > 0$, so $\mathbb{E}[e^*(t)] \le (t+2)/\mu$.
- **Linear-growth condition:**
  - For fixed $s\ge 2$, symbolic expansion confirms $\mu(1-15p^2)-2 = s^2/m + O(m^{-2}) > 0$ for large $m$ (checked for $s=2,3,4,5$; for $s=1$, $\mu(1-15p^2)-2 = -1/m - 31/m^2 + O(m^{-3})$ and never holds).
  - For $s=2$, $(\mu(1-15p^2)-2)m^4(m-1)^3 = 4m^6 - 506m^5 + 1012m^4 + 4638m^3 - 16908m^2 + 18360m - 6480$ (degree $6 \le 7$). Value at $m=124$ is $-45{,}318{,}858{,}864 < 0$; at $m=125$ is $+72{,}761{,}538{,}520 > 0$. Forward differences of orders $0,\dots,6$ at $m=125$ are $[72761538520,\, 127806086600,\, 10199420248,\, 488966520,\, 15539088,\, 306480,\, 2880]$, all strictly positive (and $15p^2 = 183027/12012500 < 1$ at $m=125$, decreasing in $m$). Hence positive for all $m \ge 125$.

---

## 5. Section 3 ($d = m-2$, $10 \le m \le 124$) — **PROVED**

- **Round-robin exact rational limit:**
  - Independent DFS enumeration yields $321$ labelled patterns collapsing into $139$ isomorphism classes (uniquely indexed by 4-bit incidence-mask multisets; verified $\sum w = \binom{m}{2}^4$ at $m=9,10,20$).
  - For $m \ge 9$, all $m - |U| \ge 1$ outside counters lie in every $h(u)$, so they remain equal forever and a single representative counter is exact.
  - Strict-ordering block induction is valid: if $y^{(k)}_c > y^{(k)}_e$ at every step $k$ of a block whenever $D_c > D_e$, then $y^{(k)}+nD$ preserves all pairwise order comparisons for every $n\ge 0$, fixing the asymptotic rate vector to $D/(4L)$.
  - Verified that all $139$ isomorphism classes satisfy this condition after 40 rounds, with block lengths $L=1$ (98 classes), $L=2$ (40 classes), $L=3$ (1 class).
- **All-distinct dominance & truncated Markov chain:**
  - At every step $t\ge 1$, at least $d=m-2$ counters equal $M(t)$, so at most 2 counters lag behind.
  - Since the CMS-CU update on $S$ is $y'_c = \max(y_c, 1+\min_S y)$ (monotone coordinatewise) and capping lags $>3$ at $3$ only raises counters ($\mathcal{T}(y) \ge y$), coupling the two processes on identical hash sets gives $Y(t) \le \tilde{Y}(t)$ and $e^*(t) \le M(\tilde{Y}(t))$ deterministically.
  - Solved the exact 10-state lag-pair Markov chain on $\{(a,b):0\le a\le b\le 3\}$ via exact `Fraction` Gaussian elimination for every $m=10,\dots,124$ (unique strictly positive stationary distribution in every case).
- **Selected exact recomputations (and full range $10 \le m \le 124$):**

| $m$ | Round-robin exact limit | All-distinct upper bound | Margin |
|---:|---|---|---:|
| 9 | $114407/279936 \approx 0.408690$ | $\approx 0.414481$ | $-0.005791$ |
| 10 | $1730567/4100625 \approx 0.422025$ | $869874424749/2064626788457 \approx 0.421323$ | $+0.000702$ |
| 11 | $360011/831875 \approx 0.432771$ | $31785944082875/74414034697823 \approx 0.427150$ | $+0.005621$ |
| 20 | $309907421/651605000 \approx 0.475606$ | $11222636150185216/24600610887408673 \approx 0.456193$ | $+0.019413$ |
| 60 | $11289226681/22720051875 \approx 0.496884$ | $\approx 0.484111$ | $+0.012773$ |
| 124 | $35177034102214/70460539860987 \approx 0.499244$ | $\approx 0.492124$ | $+0.007120$ |

Every integer $m \in [10, 124]$ strictly passes (minimum margin $+0.000702$ at $m=10$). Combined with Theorem 2 ($m \ge 125$), $d=m-2$ is proved for all $m \ge 10$.

---

## 6. Verification of Every Number in `claim.md` — **PROVED**

- `m=9, d=7, abcdab`: `68863/31104 ≈ 2.2140` vs `2.2111` — exact match (`2.21396` vs `2.21113`).
- `d=m-1, every m>=12`: `aabcddeeaabc` — proved.
- `d=m-2, every m>=10`: `m=20` rate `0.4756` vs `0.4562` (`4.3% more`) — exact match (`0.475606` vs `0.456193`, `+4.26%`, rounds to `4.3%`).
- `Scope` exploratory Monte Carlo numbers (`(20,10,24) +0.5%`, `(40,10,64) +0.8%`, `(30,6,80) +0.4%`): independently reproduced with vectorized NumPy simulation ($T=500, n=2000$, seed `12345`): `+0.464%` ($z=+3.1$), `+0.780%` ($z=+7.8$), `+0.407%` ($z=+3.7$), all consistent with the reported percentages.

---

## Commands / Programs Run

1. `urllib.request` fetch of `https://arxiv.org/html/2405.12034v2` to verify Section 2, Assumption 2.1, Conjecture 4.1, Proposition 4.1, and Theorem 5.1 verbatim.
2. Python `fractions.Fraction` exact enumeration of `abcdab` ($36^3$ triples + exact $X_Q$ expectation) and exact 6-step all-distinct Markov chain at $m=9, d=7$.
3. Python + `sympy` symbolic verification of all 52 set partitions for $G_r$, 12-step birth–death chain for $G^*$, shifted polynomial $m^{11}(G^*-G_r)|_{m=12+x}$, plus full-counter brute-force enumeration for $m=2,\dots,10$.
4. Python + `sympy` verification of Theorem 2(i) across all $1+12$ deterministic configurations ($t=1..25$), $s=2$ degree-6 polynomial and forward differences at $m=125$, and rational series expansions for $s=1,\dots,5$.
5. Python `fractions.Fraction` enumeration of all 321 labelled patterns (139 classes), strict-ordering block certification, and exact 10-state Markov chain solver across all $m=9,\dots,124$.
6. Vectorized NumPy Monte Carlo check ($T=500, n=2000$) of the three `Scope` parameter triples in `claim.md`.
