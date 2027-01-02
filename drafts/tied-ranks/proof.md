# Candidate argument for the three limits

**Open review draft.** All claims below are provisional, unconfirmed and unscored. A second AI model family checked the main argument on 2 January 2027 and found that it holds. Priority review is pending. See the [questions and related work](README.md#where-the-argument-may-overlap-earlier-work).

## Rule

Take $N=n+m$ real observations in two groups X and Y of positive sizes $n,m$. Assign midranks $R_i$ in the combined sample. In a tie block of size $t$ ending at cumulative count $c$, the centered doubled rank is

$$r_i=2R_i-(N+1)=2c-t-N.$$

The scores sum to zero. Define $S=\sum_{i\in X}r_i=2U_X-nm$, where $U_X$ counts X wins over Y with half credit for ties. Under a uniform allocation of $n$ labels without replacement,

$$\mathbb E S=0,\qquad \sigma^2=\mathrm{Var}(S)=\frac{nm}{N(N-1)}\sum_i r_i^2.$$

Indeed each inclusion indicator has variance $nm/N^2$, and distinct indicators have covariance $-nm/[N^2(N-1)]$. With tie sizes $t_j$, including singletons,

$$\sum_i r_i^2=\frac{N^3-\sum_j t_j^3}{3}.$$

Before averaging ties the sum is $(N^3-N)/3$. Replacing a block by its average removes $(t_j^3-t_j)/3$.

Let $z=\Phi^{-1}(0.975)$. Reject if $\sigma>0$ and $|S|-1\ge z\sigma$. The 1 in doubled units is the half-unit correction for $U_X$. This is the real-arithmetic rule corresponding to the two-sided normal branch of [SciPy 1.13.1](https://github.com/scipy/scipy/blob/v1.13.1/scipy/stats/_mannwhitneyu.py#L177-L200). The discussion concerns this rule even for untied data. Automatic selection can use a different branch there. We make no assertion about floating-point equivalence for arbitrary array sizes.

Let $C_N$ be the supremum of the conditional rejection probability over pooled observations and group sizes. Let $B_N$ impose $n=m=N/2$. For even $N$ let $I_N$ be the supremum for balanced groups drawn independently from one common law on the real line, with no conditioning on the pool. Exchangeability makes each iid rejection probability an average of conditional probabilities. The law can vary with $N$.

## Conditional allocations with variable sizes

Chebyshev gives $C_N\le 1/z^2$. Consider one low observation, $N-2$ equal central ones and one high observation. The only nonzero scores are $\pm(N-1)$. Only splitting the extremes across groups can reject. The split probability and variance are

$$q=\frac{2nm}{N(N-1)},\qquad \sigma^2=(N-1)^2q.$$

A split rejects precisely when $q\le (N-2)^2/[z^2(N-1)^2]$. For large $N$ this holds at $n=1$ and fails at $n=\lfloor N/2\rfloor$. Increase $n$ up to the last admissible value on that half. The successive steps in $q$ are at most $2/(N-1)$, so $q\to 1/z^2$ and $n/N$ tends to the smaller root of $2p(1-p)=1/z^2$. Both group sizes grow. This suggests $\lim C_N=1/z^2$.

For $N=1000$, the split at $n=153$ gives a normal p-value near 0.04984 and an inclusive absolute-deviation permutation tail of $14399/55500$. At $n=154$ the split no longer rejects.

**Another finite example.** Take $m=4n$ and a single low observation among equal high ones. Then $S=-m$ or $n$ according to whether X gets the low or not, with $\sigma^2=nm$. The corrected statistics are $2-1/(2n)$ and $(n-1)/(2n)$. For $n\ge13$ only the first rejects, giving conditional probability $1/5$. For $n=12$ neither rejects. Under iid draws with low probability $1/N$, the event of exactly one low, in X, alone gives rejection probability

$$\frac15(1-1/N)^{N-1}>\frac{1}{5e}\quad(n\ge13).$$

This is a lower bound for an **unbalanced** iid example. It does not enter the balanced optimization below.

## Balanced conditional allocations

Write $k=N-\max_j t_j$. The case $k=0$ never rejects. Consider any sequence of deterministic pools.

**Many exceptions.** If $k\to\infty$, using $\sum_j t_j^3\le N(N-k)^2$ gives

$$\sum_i r_i^2\ge N^2k/3,\qquad
\frac{\max_i r_i^2}{\sum_i r_i^2}\le\frac{3}{k}.$$

At sampling fraction one half this implies the condition of [Li and Ding, Theorem 1](https://arxiv.org/pdf/1610.04821#page=5): the maximum squared centered value divided by the finite-population variance times the smaller sample size tends to zero. Thus $S/\sigma$ tends in law to a standard normal. Also $1/\sigma\to0$. The limiting rejection probability is 0.05.

**Fixed positive number of exceptions.** Let $r_*$ be the score of the largest tie block. It is $O(k)$, and each exceptional score is $\pm N+O(k)$ according to its side of that block. With inclusion indicators $J_i$ for X,

$$S=\sum_i (J_i-1/2)(r_i-r_*).$$

The common block drops out. On the exceptions, any given membership pattern with $a$ labels in X has probability $\binom{N-k}{N/2-a}/\binom{N}{N/2}\to2^{-k}$. Also $\sigma/N\to\sqrt{k}/2$ by the variance formula. Fixed sign changes preserve the law of independent fair signs, so $S/\sigma$ converges in distribution to their sum divided by $\sqrt{k}$. This applies uniformly for fixed $k$ since only finitely many ordered exception patterns are possible.

For $D_k\sim\mathrm{Binomial}(k,1/2)$ set

$$b_0=0,\qquad b_k=\Pr\bigl(|2D_k-k|\ge z\sqrt{k}\bigr),\quad k>0.$$

The rejection event implies $|S/\sigma|\ge z$. The closed-set bound for weak convergence gives a limsup at most $b_k$, **including** any mass exactly on the threshold.

The [checker](verify.py) gives a maximum of $1/8$ at $k=4$ for $k<100000$. For larger $k$ apply the [iid Berry–Esseen bound of Shevtsova](https://arxiv.org/pdf/1111.6554#page=1) with constant 0.475. A fair sign has variance and third absolute moment one. Symmetry lets us double the inclusive lower tail at $-z$, giving

$$b_k\le 0.05+0.95/\sqrt{k}<0.05301\qquad(k\ge100000).$$

Take pools approaching the supremum along a subsequence realizing the limsup. Pass again to $k$ fixed or tending to infinity. The preceding arguments give $\limsup B_N\le1/8$. Four low observations with the rest equal and high have limiting probability $2/16$ because the extreme standardized magnitude is 2 and the next one is 1. This gives the matching candidate lower bound along all even sizes.

## Balanced iid draws

For a sequence of common laws let $p_N$ be the largest atom mass, zero for atomless laws. A positive supremum of atom masses is attained since there are only finitely many atoms above half that supremum. Along any subsequence we can pass to one where $N(1-p_N)$ has a finite limit or tends to infinity.

**Diverging mean.** For fixed $K$, a tie block of size at least $N-K$ must contain one of the first $K+1$ draws. Given the value of any one of those draws, each of the other $N-1$ draws independently differs from it with probability at least $1-p_N$. Hence

$$\Pr(k\le K)\le(K+1)\Pr\bigl(\mathrm{Binomial}(N-1,1-p_N)\le K\bigr)\to0.$$

The last limit follows by Chebyshev since the mean diverges and the variance is at most the mean. The deterministic large-$k$ argument is uniform as $k\to\infty$: otherwise one could select pools with arbitrarily large $k$ and rejection probabilities bounded away from 0.05. Thus the random conditional rejection probabilities converge in probability to 0.05 and, being bounded, have means tending to 0.05.

**Finite mean.** Suppose $N(1-p_N)\to\lambda<\infty$. The number outside the dominant atom is binomial with parameters $N,1-p_N$ and tends in law to $\mathrm{Poisson}(\lambda)$. With probability tending to one, the atom gives a strict majority, so this count equals $k$. The fixed-$k$ upper bounds give a limiting upper bound

$$F(\lambda)=e^{-\lambda}\sum_{k=0}^{\infty}b_k\frac{\lambda^k}{k!}.$$

Indeed, first sum over counts through a fixed integer, bounding each conditional probability by the worst ordered pattern for that count. Bound the remainder by its probability and let the truncation grow. The count laws are tight. This avoids interchanging a pointwise limit with an unrestricted supremum.

## Mass at the cutoff

For any fixed $\lambda\ge0$ use two values, the rare one having probability $\lambda/N$ for all sufficiently large even $N$. Given $k$ rare observations, write $x$ for the number in X and $d=|2x-k|$. For $0<k<N$, the scores are $-(N-k)$ and $k$ if the rare observations are low, giving $|S|=Nd/2$ and $\sigma^2=N^2k(N-k)/[4(N-1)]$. Thus the finite corrected statistic is

$$\frac{d-2/N}{\sqrt{k(N-k)/(N-1)}}.$$

For fixed $k,x$ with $d\ne z\sqrt{k}$ the eventual decision follows from the limiting statistic. If $d=z\sqrt{k}$, then $d\le k$ and $z^2>3$ imply $k\ge4$ and $d\ge4$. In that case

$$1-\sqrt{(N-k)/(N-1)}
\ge \frac{k-1}{2(N-1)}>\frac{2}{Nd}.$$

Consequently $d-2/N>d\sqrt{(N-k)/(N-1)}$. The finite statistic **exceeds** $z$ even in this equality case. No irrationality assumption on $z$ is needed. The conditional law of $x$ tends to the fair binomial at every fixed $k$, so the limiting rejection probability given that count is the inclusive $b_k$. At $k=0$ the rule never rejects.

Truncating and then removing the truncation as before gives $F(\lambda)$ for each binary sequence. Therefore $\liminf I_N\ge\sup_{\lambda\ge0} F(\lambda)$. Conversely choose laws within $1/N$ of $I_N$ along a subsequence approaching its limsup. The two regimes above bound this limsup by the larger of 0.05 and $\sup F$. The lower calculation below exceeds 0.05, so the proposed sharp identity is

$$\lim_{\substack{N\to\infty \\ N\text{ even}}} I_N
=\sup_{\lambda\ge0} F(\lambda).$$

This argument concerns a sequence of binary laws. It makes no claim that binary laws maximize rejection at every finite size.

## Arithmetic checks

[verify.py](verify.py) uses integers and rational numbers. The calculations below would enclose $\sup F$ in **(0.05304911203, 0.05304911204)**. Connecting that interval to $I_N$ depends on the candidate argument above.

1. **Quantile.** Bound $\pi$ by Machin’s formula $16\arctan(1/5)-4\arctan(1/239)$. Integrate the power series for $\exp(-t^2/2)$ from zero to each endpoint and compare to $(19/40)\sqrt{2\pi}$. Successive partial sums bracket the two series by alternating remainders (the integrated terms decrease for arguments below 2). This gives $1.95996398<z<1.95996399$.
2. **Fair signs.** For $4\le k<100000$, both rational endpoints give the same largest integer $j$ with $k-2j>z\sqrt{k}$, using integer square roots. The strict quantile bracket then excludes equality with the true cutoff in this range. The two-tail count is $2\sum_{i=0}^j\binom{k}{i}$. The last index stays fixed or rises by one, as checked at every step. If the old count is $T$ and the old row ends at index $r$, Pascal’s rule gives $2(T-\binom{k-1}{r})$ when fixed and $2(T+\binom{k-1}{r+1})$ when advancing. Divide by $2^k$ and round outward in units of $1/S_0$ with $S_0=10^{14}$. Use 0.05301 as the upper bound from 100000 onward.
3. **Poisson truncation.** Write $w_j=\lambda^j/j!$ and $L=100$. Up to mean 25 the ratio of omitted to retained weight is at most $[w_L/\sum_{j=0}^L w_j]\,25/(L+1-25)$ by geometric summation. The fraction in brackets is largest at 25, as seen by dividing through by $w_L$ for positive means. The checker bounds the ratio by less than $1/S_0$. Removing or restoring that tail changes any normalized average of values in $[0,1]$ by less than one rounding unit.
4. **Means through 25.** Let $u_j$ be upward-rounded integer units for $b_j$ and $H=5304911204000$. For $t=\lambda/25$, bound the truncated average above by $(H-1)/S_0$ by checking nonnegativity of

   $$L!\sum_{j=0}^L(H-1-u_j)(25t)^j/j!.$$

   Its degree-$L$ Bernstein coefficient at $i$ is $\sum_{j\le i}\binom{i}{j}(L-j)!\,25^j(H-1-u_j)$. This follows by expanding each monomial in the Bernstein basis. The basis is nonnegative on the unit interval. Midpoint subdivision gives nonnegative coefficients on 13 subintervals, with maximum depth 12. The code uses adjacent sums in place of averages and multiplies each row endpoint at level $j$ by $2^{L-j}$, a common positive rescaling of each child by $2^L$.

5. **Larger means.** Split the Poisson count into independent parts of means 25 and $\lambda-25$. Conditioning on the second shifts the first by a nonnegative integer. With the first part truncated as above, the checker tries every shift through 100000. Beyond this, the uniform large-$k$ bound suffices. The largest rounded upper average is at shift zero and at most 0.05302750454165 before restoring the omitted tail.
6. **Lower witness.** At $\lambda=24.3363$, the truncated average with downward-rounded values exceeds $(5304911203000+1)/S_0$. One rounding unit covers the missing tail. This gives a lower bound without assuming an optimizing mean.
7. **Finite example.** For $N=10000$, $n=m=5000$, $p=24.3363/N$, sum the rejecting weights $\binom{n}{x}\binom{n}{k-x}p^k(1-p)^{N-k}$ for $k\le100$. The two quantile endpoints give identical decisions throughout. Assigning all remaining mass first to acceptance and then to rejection gives the interval **(0.05277056765519, 0.05277056765520)**. This finite result concerns this one law only.
