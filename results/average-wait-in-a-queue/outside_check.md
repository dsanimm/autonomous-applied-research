> **What this is.** The report of GPT-6.2 Sol, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee report on the GI/GI/1 waiting-time bounds

Theorems 1–3 and Proposition 4 hold in the stated i.i.d. setting. I supply a self-contained finiteness argument for (1), a stationary coupling for the limit in Proposition 4, and a reproducible rational certificate for Theorem 3. The comparison in Theorem 1 is with Daley’s separate two-moment bound, equation (1.5) of his 1977 paper. The general priority of the new bounds remains provisional.

## 1. Idle-time identity

**PROVED.** The stopped-quadratic argument works with two moments. The stationary Lindley solution exists and is finite almost surely by the negative-drift random-walk supremum representation. The solution depends on past increments, so $W$ is independent of the next increment $X=V-U$. Since $W\geq 0$, $I=(-W-X)^+\leq |X|$, and $W'=(W+X)^+$ satisfies $|W'-W|\leq |X|$. The identity $\phi_K(W+X)=\phi_K(W')+I^2$ holds on both sides of zero. For each $K$, the convex Taylor remainder lies in $[0,X^2]$ by the 2-Lipschitz derivative, and it equals $X^2$ eventually on each sample path as $K\to\infty$.

**GAP you can fix** in the self-contained presentation. The text uses the standard finiteness result $EW<\infty$. Here is a direct proof. For any $K>0$ first apply stationarity to the bounded function $\min(\phi_K(w),M)$ on $w\geq0$. Its one-step difference in absolute value is at most $2K|W'-W|\leq 2K|X|$. Dominated convergence as $M\to\infty$ gives $E[\phi_K(W')-\phi_K(W)]=0$ as the expectation of a difference. Consequently

$$
2\varepsilon E[\min(W,K)]=E R_K-E I^2\leq E X^2.
$$

Dominated convergence for $R_K$ and monotone convergence for $\min(W,K)$ prove finiteness and (1) together. Stationarity in the linear recursion then gives $EI=\varepsilon$. In the exact lattice example in the numerical script has $EW=EI=1/4$, $EI^2=1/8$, $EX^2=1/4$.

## 2. The function $m$, its root, and (3)

**PROVED.** The sum is locally finite in $x$ for $\rho>0$. Each summand is continuously differentiable including at its activation point. Each squared positive part has a convex, nondecreasing, 2-Lipschitz derivative. Summing with weights of total mass 1 preserves the stated properties and gives the derivative bound. Conditioning on $J=0$ and using the geometric residual law gives both recurrences. On $0\le T\le 2(b-\rho)$, the residual $m(b-\rho-T/2)-T^2/4$ is continuous and strictly decreasing, with strictly opposite endpoint signs. This proves (3), $a>\rho$, and the properties of $f$.

## 3. Quadratic minorant and the key lemma

**PROVED.** Write $D_0=m(\delta-\rho)$, $\Delta=(\delta^2-D_0)/b$ and $q=\delta/b\in(0,1)$. Direct substitution gives $Q(b)=D_0+b\Delta=\delta^2$, $Q'(b)=2\delta$, and $E Q(U)=D_0+\Delta=f(y)$. The numerator of $\gamma$ increases strictly since its derivative is at least $2(1-\rho)$. It is zero at $\delta=0$ and equals $b$ at $\delta=a$, using $m(a-\rho)=\Theta^2/4$. Thus $0<\gamma\leq1$ on the actual minorant domain.

- For $u>y$, tangency at $b$ gives the exact difference $(1-\gamma)(u-b)^2$. For $0\le u\le y$, the tangent to $m$ at $\delta-\rho$ gives $\Phi(u)\ge D_0+su$ with $s=m'(\delta-\rho)$. Since $y/b\le1-q$ and $\gamma\ge0$, one needs only $(1+q)\Delta-2q\delta\le s$.
- For $\delta<\rho$ the difference from $s=0$ is $-q(1-q)\delta$. For $\delta\ge\rho$, convexity of $m'$ gives the upper trapezoid bound $\Delta\le \rho(s+q)$, including the boundary $\delta-\rho=0$. The difference from $s$ is then bounded above by $qs+(1+q)\rho q-2q\delta\le -\rho q(1-q)$. The first inequality follows from $(1+q)\rho-1\le q$ with $s\ge0$, regardless of the coefficient’s sign.
- At $u=0$ the lower branch meets $Q(0)=D_0$. At $u=y$, both formulas for $\Phi$ give $\Theta^2/4$, so the proof covers point mass exactly there. For $y\ge a$, the target is zero and both branches of $\Phi$ are nonnegative, including $y=a$.

Numerical corroboration covered 6,000 discrete laws and 59,209 law/state pairs. In 27,709 pairs the law put positive mass at $y$. There were 43,517 support evaluations at zero, 148,726 evaluations with $u\le y$, 100,275 with $u>y$, and 20,055 pairs with $y\ge a$. Among the other pairs, 10,501 had $\delta<\rho$ and 28,653 had $\delta\ge\rho$. The smallest moment-inequality slack divided by $\max(1,b^2,f(y))$ was $-6.43\times10^{-16}$, within floating-point rounding.

## 4. Theorem 1 and the Daley comparison

**PROVED.** Apply the lemma conditionally on $Y$. The independence and mean of $V'$ give $f((Y-U)^++\rho)\le E[f(Y')\mid Y,U]$ by convexity. The stationary sojourn marginal cancels the expected potential, which is bounded. The idle terms are integrable since $I\le U$. The result follows from (1).

For Daley (1.5), set $T_D=\varepsilon b$ and $x=b-\rho-T_D/2=\rho c+\varepsilon b/2>0$. With $Z=(x-\rho J)^+$, $EZ\ge x-\rho c=T_D/2$. The atoms at $J=0,1$ have distinct values and strictly positive probabilities. In fact $\operatorname{Var}(Z)\ge (c/b^3)\min(x,\rho)^2>0$. This gives $m(x)>T_D^2/4$ and strict improvement for the entire open domain, including arbitrarily small positive $\rho,c$ and $\rho$ arbitrarily close to 1. I also checked 56 extreme pairs, spanning $c=10^{-12}$ to $10^{12}$ and $\rho=10^{-12}$ to $1-10^{-12}$. The variance lower bound establishes strictness even when double precision rounds both roots to the same value. [Daley (1977), equations (1.5) and (3.3)](https://link.springer.com/content/pdf/10.1007/BF00538417.pdf)

**FALSE** if the comparison includes Daley’s original equation (1.6), which uses the moments of $D=(U-V)^+$. For equiprobable $U\in\{0.9,1.1\}$ and $V=0.5$, $D=U-V>0$ and Daley’s idle-moment lower bound $\varepsilon^2 ED^2/(ED)^2$ equals $EX^2$. His upper bound is zero, the true mean. Theorem 1 gives about 0.00563433. Cite (1.5) explicitly. [Daley (1977), equations (1.6) and (3.4)](https://link.springer.com/content/pdf/10.1007/BF00538417.pdf)

**PROVED** for the dependence remark with the ordinary chronological filtration, in which $V_n,W_n,Y_n$ are in the past at the draw of $U_n$, and $W_{n+1}$ is measurable before drawing $V_{n+1}$. The conditional means imply $E[X_n\mid W_n]=-\varepsilon$ and $E[V_nU_n]=\rho$. Those identities replace the two uses of independence in (1). The conditional lemma and Jensen step then hold under the stated conditional-moment assumptions.

## 5. Theorem 2

**PROVED.** Let $\ell=\log 2$, $k_0=1-\ell$, $e=\varepsilon/2$. The candidate is in the interval for (3), since $x=e+\ell c>0$ and $T>0$.

- **5(a).** $T_D=2e(1+c)\ge 2(e+k_0c)$ when $e\ge k_0$, including the threshold. The strict comparison from Theorem 1 applies.
- **5(b).** The $J=0$ term is enough if $h(c)\ge0$. For $e<k_0$, both terms in $k_0(1+c)^{3/2}+(e-k_0)(1+c)^{1/2}$ are convex. Thus $h$ is concave, with $h(0)=0$ and $h(2)>0.0986931594$. The chord proves the claim on the entire closed interval, with equality at $c=0$ and strictness for $c>0$.
- **5(c), derivative and endpoint at $\rho=1$.** On $[0,1]$, differentiating is justified by the fixed geometric law’s second moment and the uniform bound $D^+\le1/2+\ell c$. The derivative is Lipschitz and the given formula for $G''$ holds almost everywhere. The first derivative is continuous up to both boundaries, even if $\ell c$ is an integer. The mixed Poisson law has geometric mass $c^j/(1+c)^{j+1}$. Conditional Jensen at $\rho=1$ gives $G(1)\ge0$, with $E(\ell-E)_+^2=\ell^2-2\ell+2(1-e^{-\ell})=k_0^2$ for unit exponential $E$.
- **5(c), convexity.** For $\rho<1$, all $j\le\ell c$ are active. The $j=0,1$ contribution is $(1+10c)/(1+c)^2$, at least 1 precisely for $0\le c\le8$, including $c=8$. When $c>8$, $n=\lfloor\ell c\rfloor\ge5$, each geometric factor is at least $1/2$ on $j\le n$, and the sum of odd squares is at least $c\ell(11)(13)/3>33c$. The resulting $33c/[2(1+c)]$ exceeds 1. Absolute continuity of $G'$ gives convexity up to $\rho=1$.
- **5(c), slope for $2\le c\le5$.** The $J=0,1$ lower estimate applies since $\ell c>1$. The resulting difference is concave and has strictly positive endpoint margins $0.47664925$ and $0.50938929$, so its chord is positive throughout.
- **5(c), slope for $5\le c\le7$.** The first four terms are active because $5\ell>3$. The sum of the $1+2j$ weights is 16 and the $j(1+2j)$ sum is 34. The linear lower bound minus $k_0c(1+c)$ is concave. Its endpoint margins are $3.20863674$ and $8.06652233$. Using three-decimal values, the respective comparisons are $12.414>9.206$ and $25.250>17.184$.
- **5(c), slope for $c\ge7$.** Here $n\ge4$. The factor $n(n-1)/(n+1)^2$ is increasing for $n\ge4$ and its minimum is $12/25$. The finite sum bound follows from $\sum_{j=0}^n j(n-j)=n(n^2-1)/6$ and $x<n+1$. Also $c^2/(1+c)$ increases, with value $49/8$ at $c=7$. The last linear coefficients are $0.16318208\ldots>0.11370564\ldots$, giving a margin of $0.04947644\ldots$ including at $c=7$. Jensen for the first power gives $E(\ell c-J)^+\ge c(\ell-1/2)$, completing the slope inequality.

The supporting line at $\rho=1$ of the convex $G$ gives $G(\rho)\ge G(1)+G'(1)(\rho-1)\ge0$. The script checks all decisive constant signs with rational bounds on $\log 2$ and $\sqrt3$, plus 35 range-end evaluations and 2,500 seeded parameter evaluations. The exact signs support the stated interpolations.

## 6. Theorem 3

**PROVED** for the transcription and the reduction. Equation (3.4) in Chen and Whitt is the stated formula. Read equation (3.5) as $\delta=\exp(-(1-\delta)/\rho)$, consistent with its Lambert $W$ expression and the D/M/1 fixed point. Theorem 3.2 of that paper bounds their particular limiting two-point construction. Remark 3.3 explicitly conjectures its extension to the whole class. [Chen and Whitt (2020), Theorem 3.2 and Remark 3.3](https://www.columbia.edu/~ww2040/Chen-Whitt2020Algorithms.pdf#page=8)

**PROVED** for monotonicity. Put $I_d(\eta)=\int_0^1(1-s)^d e^{-\eta s}\,ds$. Integration by parts gives $\rho=I_0$, $\varepsilon=\eta I_1$, and $\eta I_2=1-2I_1$. Thus $r=I_2/I_1$, and differentiation gives $dr/d\eta=\operatorname{Var}_{\eta}(1-s)>0$ under the probability density proportional to $(1-s)e^{-\eta s}$. Since $\rho=I_0$ strictly decreases, $r$ decreases in load. At $\eta=0$ the integral ratio is $2/3$, and as $\eta\to\infty$ the tilted distribution concentrates at 0, giving $r\to1$. Therefore $0<T<2(b-\rho)$ for the candidate $T=\varepsilon+rc$ since $x=\varepsilon/2+(1-r/2)c>0$.

**GAP you can fix** for the missing computer certificate. The independent certificate below closes the gap and proves both ranges. For $0<c\le9/10$, $e\le1/4<r/2$ makes $h$ concave by the same decomposition as in Theorem 2. At $c=9/10$ I certified $x^2/(1+c)-(T/2)^2>0$ on eight closed subintervals of $[0,8/5]$ in $\eta$. The minimum lower enclosure was approximately $0.0017473382$. The $c=0$ endpoint follows directly from Jensen in (1), giving Kingman’s bound, identical to (3.4) there.

For $9/10\le c\le2$, I independently bisected the rational rectangle $[0,8/5]\times[9/10,2]$, giving **695 closed boxes** with maximal bisection depth 12. The minimum lower enclosure of $G$ was approximately $9.0844\times10^{-6}$. On each box the first term takes the lower endpoint for $x$ and upper endpoint for $\rho$, and uses $J_{c_{\rm hi}}$, which is stochastically largest because $P(J_c\ge j)=(c/(1+c))^j$. The second term uses the upper $T/2$. The integral expansion is $I_d=d!\sum_{n\ge0}(-\eta)^n/(n+d+1)!$, with decreasing term magnitude on this full interval. Partial sums at orders 21 and 20 enclose the integral. The signs, box partitions, and $\rho(8/5)<1/2$ are checked in exact fractions. Displayed margins alone are converted to floats. Both proofs include their shared $c=0.9$ boundary and load $\rho=1/2$. The endpoint $\eta=0$ is included in the enclosure by continuous extension.

**FALSE** if “elsewhere it stays open” means every point outside the stated rectangle is unresolved. The same rational certificate covers down to $\rho(8/5)=(1-e^{-8/5})/(8/5)<1/2$ for $0<c\le2$. At $c=1,\eta=8/5$, the exact lower enclosure is about 0.03293. Say instead that the conjecture over the full parameter space remains unresolved by this proof.

## 7. Proposition 4 and the reported numbers

**GAP you can fix** in the passage from convergence of batch service laws to convergence of stationary sojourns. Here is a coupling that proves the proposition. The Bernoulli gaps form independent batches separated by time $b$, with size geometric of mean $b$. At the last customer of a batch, the sojourn time is the batched queue’s waiting time plus the complete batch service. After normalizing time by $b$, couple the service of each batch as $S_b=\rho\lceil E/[-\log(1-1/b)]\rceil/b$, with fresh unit exponentials $E$. Then $S_b\to\rho E$ almost surely and $S_b\le\rho(E+1/b)$. For fixed $\rho<1$, choose $B>1$ so that $\rho(1+1/B)<1$. On one common past sequence, the dominating increments $\rho(E+1/B)-1$ have negative drift, so eventually every past partial sum is negative by the strong law. All stationary waiting-time suprema for $b\ge B$, and their limit, are therefore maxima over a common almost surely finite random horizon. This yields almost sure convergence of waiting and sojourn at batch epochs.

**PROVED** with that limit justified. The stationary D/M/1 sojourn is exponential with rate $\eta$. If $Y\sim\mathrm{Exp}(\eta)$, then $(Y-1)^+$ has an atom $1-\delta$ at zero and an exponential component of weight $\delta=e^{-\eta}$. Convolution with the next independent exponential service of mean $\rho$ has transform $\eta/(\eta+s)$ because $1-\delta=\rho\eta$. This is the stationary law by the negative drift. At customer epochs $U=b$ with probability $1/b$. Conditional on this event the normalized end-of-batch sojourn has the batched stationary law. Writing $D_b=(1-Y_b)^+$ for its normalized idle time gives $EI=ED_b$ and $EI^2=b ED_b^2$. Bounded convergence gives $ED_b\to\varepsilon$ and $ED_b^2\to1-2\varepsilon/\eta$. Thus (1) forces $k\le r(\rho)$ for every fixed $\rho<1$, and then $k\le2/3$ as $\rho\uparrow1$.

**PROVED** for the four rounded values at $c=c_s^2=4,\rho=0.9$.

| Quantity | Independent calculation | Two decimals |
| --- | ---: | ---: |
| Daley (1.5) | 36.000000000000 | 36.00 |
| Theorem 2 | 34.972588722240 | 34.97 |
| Theorem 1, $\Theta\approx2.851103499208$ | 34.824448250396 | 34.82 |
| Limiting two-point construction | 34.721484158590 | 34.72 |

For the last value I independently summed Spitzer’s series for the batch queue with deterministic interarrival 5 and service $0.9N$, with $N$ geometric on the positive integers of mean 5. The $n$-batch sum has a negative-binomial count. I used 6,000 horizons, bounded the inner PMF tail by a geometric envelope and the remaining horizons by an exponential tilt. The total truncation bound was about $3.83\times10^{-12}$, excluding floating-point rounding. Adding $\rho c+\rho^2c_s^2/(2\varepsilon)$ as in the established two-point decomposition gives the row above and agrees with the published table. [Chen and Whitt (2020), equation (3.2) and Table 1](https://www.columbia.edu/~ww2040/Chen-Whitt2020Algorithms.pdf#page=11)

**PROVED** for “smaller when $\rho>0.387$” as a sufficient condition. The exact crossover for $c>0$ is $\rho>2\log 2-1=0.386294361120\ldots$, obtained by comparing $2(1-\log 2)\varepsilon$ to $\varepsilon^2$. The bounds tie at the exact crossover. An interpretation of 0.387 as the exact threshold is **FALSE**, for example at $\rho=0.3865,c=1$.

## 8. Prior work and provenance

- **PROVED** for the match with Daley (1977), equation (1.5), and the survey’s equation (3.4). The survey distinguishes the sharper law-dependent equation (3.6) and shows that Stoyan’s separate two-moment refinement (4.13) is weaker than (3.4). Section 10.10 gives the geometric-batch reduction and the same candidate limiting coefficient as $c\to\infty$ in (10.16) and (10.17) for deterministic services. This is direct prior work for Proposition 4. Conjecture III already proposes exactly the arrival coefficient of Chen and Whitt (3.4) in the general bound (10.1), paired with the service coefficient in (10.3). [Daley (1977)](https://link.springer.com/content/pdf/10.1007/BF00538417.pdf) · [Daley, Kreinin and Trengove (1992), pp. 183–189 and 209–211](https://www.columbia.edu/~ww2040/8100F16/Daley_Kreinin_Trengove_1992.pdf)
- **PROVED** for the distinction from Calo–Schwartz. Their earlier scalar root uses $E(w+V-U)_+^2$, determined by the increment law. It can give a lower numerical bound with that information. For equiprobable $U\in\{0.49,1.51\}$, $V=0.5$, it is $0.1/(\sqrt 2-1)\approx0.024142$, while Theorem 1 gives at least $0.13005$, using $m(x)\le x^2$. Here Daley (1.6) gives $0.0101$ as well. The Calo and Schwartz root requires increment-law information beyond the four separate moments. [Calo and Schwartz (1977)](https://pubsonline.informs.org/doi/10.1287/moor.2.3.240) · [1992 survey, equations (4.9)–(4.10)](https://www.columbia.edu/~ww2040/8100F16/Daley_Kreinin_Trengove_1992.pdf#page=12)
- **PROVED** for the stated information requirement of Rosberg’s published 1987 result. The publisher’s abstract specifies inputs beyond the first two separate moments and improvement in examples with low delay probability. I could verify the abstract, with the detailed formulas unavailable from the accessible publisher page. [Rosberg (1987)](https://www.cambridge.org/core/journals/journal-of-applied-probability/article/abs/bounds-on-the-expected-waiting-time-in-a-gig1-queue-upgrading-for-low-traffic-intensity/295FE48F99EB505414D6DDCE65ECB60B)
- **PROVED** for the claim that van Leeuwaarden’s counterexample targets the proposed sharp two-point limit. The preprint’s certified lower value $0.414027995765$ exceeds that example’s two-point limit $0.4136751\ldots$. The paper leaves the sharp bound open. The claim about the universal validity of (3.4) is a different conjecture. [Van Leeuwaarden (2026), Sections 4–5 and Appendix A](https://arxiv.org/html/2612.14595v1)
- **GAP you cannot fix** for exhaustive priority. I found no earlier proof of Theorem 1’s root, Theorem 2’s universal constant, or Theorem 3’s distribution-free rectangle in the sources searched. Beyond the items above, the reviewed Shanthikumar comparison recovers the usual upper bounds, the idle-period literature treats distributional refinements and special cases, and Bertsimas and Natarajan recover Kingman and Daley and report further refinements using higher moments. Absolute novelty and absence of any stronger bound remain open to further literature checking. [Shanthikumar (1983), Table 1](https://orsj.org/wp-content/or-archives50/pdf/e_mag/Vol.26_02_118.pdf#page=7) · [Wolff and Wang (2016)](https://www.cambridge.org/core/journals/advances-in-applied-probability/article/abs/idle-period-approximations-and-bounds-for-the-gig1-queue/8035F98486C1C5E2C62602C0CBBEB35A) · [Bertsimas and Natarajan (2007), Sections 1–3](https://www.mit.edu/~dbertsim/papers/MomentProblems/A%20semidefinite%20optimization%20approach%20to%20the%20steady-state%20analysis%20of%20queueing%20systemst.pdf)
- **GAP you cannot fix** for the provenance of the claim’s 300 pre-registered simulations. The scoped folder supplied neither the preregistration nor those runs. The new seeded calculations concern the lemma and the algebraic bounds. The mathematical conclusions above are independently supported.

For attribution of (1), Daley gives the same relation in equation (3.2) and points to Kingman (1970) for its validity without assuming a finite waiting-time second moment. Marshall (1968) also studies idle moments and waiting bounds. [Daley (1977)](https://link.springer.com/content/pdf/10.1007/BF00538417.pdf) · [Kingman (1970)](https://academic.oup.com/jrsssb/article/32/1/102/7027133) · [Marshall (1968)](https://ideas.repec.org/a/inm/oropre/v16y1968i3p651-668.html)

## Reproduction

Run `check_cover.py` and `check_numbers.py` from the review folder with Python 3.12.

```powershell
python -B out/check_cover.py
python -B out/check_numbers.py
```

Both use the standard library and a single computational thread. The first gives the exact rational cover and the second gives the exact lattice identity example, seeded algebra checks, and the floating-point Spitzer calculation. The verification process peaked at 18,993,152 bytes of working set. The workspace volume had more than 42 GB available. Literature review used publicly accessible web pages.
