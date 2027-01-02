# Growing groups of arbitrary relative sizes

**Open review draft · provisional · unconfirmed · unscored.** A second AI model family checked the main argument on 2 January 2027 and found that it holds. Priority and human review remain open. A second reviewer from the same model family checked all 5,594 parameter boxes by another route. That agreement does not establish the limit argument.

[Overview and prior work](README.md) · [Test definition](proof.md#rule) · [Integer checker](imbalance.py) · [Finite example](#finite-example)

## Question and proposed answer

Take $n\le m$, $N=n+m$. Draw all observations independently from one common real-valued law $P$. Use the [two-sided 5% Mann–Whitney normal approximation](proof.md#rule) with midranks, tie adjustment and the half-unit continuity correction. In doubled units, $S$ is the sum in the smaller group X of the centered pooled scores $2R_i-(N+1)$, where $R_i$ is the midrank. If $\sigma$ is its conditional standard deviation under uniform labels, reject for $\sigma>0$ and $|S|-1\ge z\sigma$, with $z=\Phi^{-1}(0.975)$. Use real arithmetic.

How large can the rejection probability be while **both groups grow**? The proposed answer, with $r=1/z^2$ and $I(w)=\sum_{j\ge0}(w^2/4)^j/(j!)^2$, is

$$
\lim_{s\to\infty}\ \sup_{s\le n\le m,\ P}\Pr_{n,m,P}(\text{reject})
=1-e^{-r}I(r)\in(0.21607948,0.21607950).
$$

This is approximately **21.60795%**. The supremum lets the common law change with the group sizes. The [balanced iid calculation](proof.md#balanced-iid-draws) instead proposes about 5.30491%. With [fixed pooled ranks and variable allocations](proof.md#conditional-allocations-with-variable-sizes), the proposed limit is $r$, about 26.03%.

**Construction approaching the proposed bound.** Use sizes $n$ and $n^2$. Give each of $-1$ and $1$ probability $w/(2n)$ and put the remaining probability at zero. First let $n$ grow with $0<w<r$ fixed, then take $w$ up to $r$. The limiting rejection event for fixed $w$ is that the smaller group contains different numbers of positive and negative observations. The order of these limits avoids making an assumption about mass exactly at the cutoff.

**Earlier work on this construction.** The lower bound follows in a few lines from the proof of Theorem 3.1 in [Kang and Ahn (2008)](https://doi.org/10.5351/CKSS.2008.15.3.403). Put scores $-1,1$ on the two rare categories and 0 on the common one in their Poisson limit for the trend test. Hold the expected number of exceptions in the smaller group at $w$ and let that group’s fraction tend to zero. The squared statistic tends to $(Y_1-Y_2)^2/w$ with independent Poisson counts $Y_1,Y_2$ of mean $w/2$. For $w<r$ it exceeds $z^2$ exactly when $Y_1\ne Y_2$. The upper bound does not follow from their result and needs the argument below.

## Reduction to signed counts

For an upper bound, consider any sequence with both sizes growing. Write $p=n/N$ and let $1-\rho$ be the largest population atom mass, zero for an atomless law. Pass to subsequences where $p\to p_0$ and $n\rho$ has a limit, possibly infinite. Constant laws never reject. In the sparse cases below, take a further subsequence on which the conditional probability of being above the dominant atom, given being outside it, tends to $\theta$.

### Many exceptions in expectation

Suppose $n\rho\to\infty$. Write $k$ for the number of observations outside the largest **observed** tie block. Then $nk/N\to\infty$ in probability.

- When $\rho<1/4$, the largest population atom supplies a sample majority with probability tending to one. The count outside it concentrates relative to its mean $N\rho$ by the binomial variance bound.
- When $\rho\ge1/4$, any observation in a tie block larger than $0.9N$ would have more than $0.9N-1$ matching observations among the others. Conditional on its value the match count is dominated by $\mathrm{Binomial}(N-1,3/4)$. An exponential binomial tail bound still vanishes after a union bound over $N$ anchors.

For a fixed pool with $k>0$, the [score calculation](proof.md#balanced-conditional-allocations) bounds the largest squared score divided by their sum of squares by $3/k$. The sufficient ratio in [Li and Ding, Theorem 1](https://arxiv.org/pdf/1610.04821#page=5) is at most $3(N-1)/(nk)$, tending to zero in probability. Also $\sigma^2\ge nmNk/[3(N-1)]$, so $1/\sigma$ vanishes. The conditional normal approximation converges along every deterministic sequence satisfying these bounds. From any subsequence take one on which the bounds hold almost surely and average the bounded conditional rejection probabilities. The resulting limit is 0.05.

### Sparse exceptions

Now $n\rho$ stays bounded, so $\rho\to0$. Let $K$ count observations outside the largest **population** atom, called exceptions. With probability tending to one that atom supplies the largest observed block and $K/N\to0$. Give each exception sign $+1$ above the atom and $-1$ below. Let $K_X$ count exceptions in X.

Subtract the common block score from all scores and center each X membership indicator at $p$. These changes leave $S$ unchanged because the scores sum to zero and exactly $n$ observations are selected. Each adjusted exception score divided by $N$ is its sign plus $O(K/N)$, by the midrank formula. Thus

$$
\frac{S}{N}=\sum_{\text{exceptions in X}}\text{sign}
-p\sum_{\text{all exceptions}}\text{sign}
+O\left(\frac{K}{N}(K_X+pK)\right).
$$

The common block’s original score is $O(K)$ and the other scores are $\pm N+O(K)$. Substitution in the conditional variance gives

$$
\frac{\sigma^2}{N^2}=p(1-p)\frac{N}{N-1} K(1+O(K/N)).
$$

Both $K_X$ and $pK$ have bounded means. The displayed score error therefore vanishes in probability.

**Positive limiting fraction $p_0$.** The count $K$ is tight. Conditional on any fixed $K=k>0$, set $t=1/k$ and $w=kp_0/(1-p_0)$. Exception locations form a uniform subset, so their X indicators tend jointly to independent Bernoulli variables with probability $p_0=wt/(1+wt)$, independent of their signs. The limiting signs are independent, each equal to $+1$ with probability $\theta$. Write $a$ for the realized fraction of plus signs and $D$ for the selected signed sum. Then $S/\sigma$ tends in distribution to

$$
Z=\frac{(1+wt)D-w(2a-1)}{\sqrt w}.
$$

Here $0<w\le k$. The **limsup** of the conditional rejection probabilities is bounded by $\Pr(|Z|\ge z)$, by the closed-set bound for weak convergence. Equality need not follow at a threshold atom. A uniform bound for every fixed $k$ suffices by truncating the tight count distribution. Zero exceptions never reject.

**Vanishing fraction with $n\rho\to w>0$.** Now $pK\to w$ in probability by the binomial variance and $K$ diverges in probability. The positive fraction tends to $\theta$. The two counts of exceptions in X tend jointly to independent Poisson variables with means $w\theta$ and $w(1-\theta)$ by the multinomial law. Their difference is $D$. The same formula for $Z$ applies with $t=0$ and $a=\theta$, again giving an inclusive upper bound on the limsup.

For the construction above, $\theta=1/2$ and $0<w<r$, so $0<z\sqrt w<1$. No integer $D$ lands on the threshold, and the finite correction vanishes on the standardized scale. Rejection tends to the probability that $D\ne0$. Equal Poisson counts have probability $e^{-w}I(w)$ by summing over their common count. Continuity as $w\uparrow r$ gives the proposed lower bound.

**Vanishing fraction with $n\rho\to0$.** With high probability X has no exceptions and $pK\to0$ in probability. On this event $|S|\le nK$. For $K>0$ the variance formula gives $|S|/\sigma=O(\sqrt{pK})$ with high probability. Thus rejection tends to zero. This direct bound avoids dividing the earlier approximation error by a vanishing scale.

It remains to bound the inclusive tail of $Z$ in both nondegenerate sparse cases. The following arguments work with **strict nonrejection** $|Z|<z$.

## Up to the first jump

Let $T$ count selected exceptions, with $T\sim\mathrm{Poisson}(w)$ when $t=0$. Write

$$
P_0=\Pr(T=0)=(1+wt)^{-1/t},\qquad \Pr(T=1)=wP_0,
$$

interpreting $P_0=e^{-w}$ at zero. Suppose $0<w\le r$. When $D=0$ the numerator of $Z$ has magnitude at most $w<z\sqrt w$, so this event is safe. For $k=1$ the rejection probability is at most $w/(1+w)<0.207$. Henceforth in this range $t\le1/2$, including zero.

Put $u=2\theta-1$ and $b_j=(w^2/4)^j/(j!)^2$. Counting equal numbers of both selected signs gives

$$
\frac{\Pr(D=0)}{P_0}
=\sum_{j\ge0}b_j(1-u^2)^j\prod_{i=0}^{2j-1}(1-it)_+,
$$

where the positive part stops the finite series. For factors $f_i\in[0,1]$, use $1-\prod_i f_i\le\sum_i(1-f_i)$. Therefore this ratio is at least

$$
I(w)-A u^2-Ht,\qquad A=\sum_j j b_j,\qquad H=\sum_j j(2j-1)b_j.
$$

Both $A,H\le0.26w^2$. Indeed, with $x=w^2/4$ we have $x\le A\le\sum_j j^2 b_j=xI(w)$, $H=2xI(w)-A$ and $I(w)\le1/(1-x)$, with $w<0.261$. Also $I'(w)=2A/w\le0.136$.

There are further safe outcomes with $T=1$. Conditional on this count, let $X$ denote the selected sign and $Y$ the sum of unselected signs divided by $k$, taking $Y=u$ in the Poisson case. Then $Z\sqrt w=X-wY$, $\mathbb E[XY]=(1-t)u^2$ and $XY\le1-t$. With $\delta=1-z\sqrt w$, strict nonrejection occurs if $XY>\delta/w$. Its conditional probability is at least $(u^2-2\delta/w)_+$. To see this, bound $XY$ by $1-t$ on this event and by $\delta/w$ elsewhere, then use $1-t\ge1/2$.

Combine this event with the disjoint event $D=0$. Since $w\ge A$, the term $-Au^2+w(u^2-2\delta/w)_+$ is at least $-2A\delta/w$. Thus

$$
\Pr(|Z|<z)\ge P_0[I(w)-0.26tw^2-0.52w\delta].
$$

The inequality $\log(1+x)\le x-x^2/[2(1+x)]$ for $x\ge0$ implies $P_0\ge e^{-w}(1+0.39tw^2)$. The bracket exceeds 0.85, so $0.39$ times the bracket exceeds 0.26 and cancels the loss proportional to $tw^2$. Also $w\delta=w(1-\sqrt{w/r})\le(r-w)/2$. Using the derivative bound gives

$$
\Pr(|Z|<z)\ge e^{-w}[I(r)-0.396(r-w)]\ge e^{-r}I(r).
$$

For the last step set $v=r-w$. Multiplying the bracket by $1+v\le e^v$ suffices since $I(r)\ge1$ and $0\le v<0.261$.

## Two further analytic ranges

**For $r<w\le0.44$**, the event $T=0$ is safe. With $T=1$ rejection requires opposite signs of $X$ and $Y$ because $z\sqrt w>1$ and $w<1$. Conditional on that count, $X$ and $Y$ are independent. By reflection suppose $\theta\ge1/2$. Then $\Pr(Y>0)\ge\Pr(Y<0)$ by comparison with fair signs, so the probability of opposite signs is at most one half. This also covers deterministic $Y$ at $t=0$. Nonrejection has probability at least $e^{-w}(1+w/2)\ge e^{-0.44}(1+0.22)>0.784$.

**For $w\ge5$**, condition on the signs in the finite case. The standardized sum has mean zero, variance one and fourth moment

$$
3+1/w-4t+wt^2\le3.2.
$$

Indeed the centered Bernoulli sum with fixed signs has standardized fourth moment $3+[1-6p_0(1-p_0)]/[kp_0(1-p_0)]$. Substitute $p_0=wt/(1+wt)$ and use $wt\le1$. In the Poisson case the centered difference has fourth moment $3w^2+w$ before standardization. Cantelli’s inequality applied to $Z^2$ gives the upper tail bound $2.2/[2.2+(z^2-1)^2]<0.216$.

## The middle range

For $0.44\le w\le5$ the [integer checker](imbalance.py) seeks a lower bound above 0.784 on strict nonrejection, even conditional on the finite signs. By reflection take $a\ge1/2$. The joint probability of selecting $i$ plus signs and $j$ minus signs is

$$
P_0w^{i+j}\frac{\prod_{s=0}^{i-1}(a-st)_+}{i!}
\frac{\prod_{s=0}^{j-1}(1-a-st)_+}{j!}.
$$

At $t=0$ this is the formula for two independent Poisson counts. The checker retains only $i+j\le14$ and uses boxes in $(w,t,a)$.

1. **Which differences are safe?** Count $d=i-j$ only if every corner satisfies

$$
|(1+wt)d-w(2a-1)|<1.959\sqrt w.
$$

   The absolute value minus the right side is convex in each variable separately, so successive interpolation covers the box. The checker further rounds the scaled threshold down by integer square root. It uses the lower and upper endpoints of $a$ for the two opposite inequalities.

2. **How much mass is safe?** Bound the products below with the largest $t$ and the smallest relevant sign fractions. At fixed $w$, $P_0$ increases with $t$ since $\log(1+x)\ge x/(1+x)$. At the smallest $t$, the logarithmic derivative of $P_0w^l$ for $l=i+j$ is $l/w-1/(1+wt)$. It can change from positive to negative but never the reverse. The minimum is therefore at an endpoint in $w$. When the smallest $t$ is zero use $(1-w/1024)^{1024}\le e^{-w}$ at each endpoint. All probability factors round down.

3. **Coverage.** For each $k=1,\ldots,31$ and each possible $a\ge1/2$, the checker restricts $w$ to $[0.44,\min(5,k)]$. It accepts 2,741 subintervals. For larger $k$ use the reciprocals of $32,40,50,64,100,160,\infty$ as successive boundaries in $t$. The six bands include the Poisson case $t=0$ and cover $1/2\le a\le1$. They give 2,853 further boxes. Each subdivision splits an interval into two closed children covering the parent. A box passes only if the lower probability exceeds 0.784. Failure to resolve a box raises an error.

Since $1-0.784=0.216<1-e^{-r}I(r)$, these bounds together cover every sparse regime. For the upper limit, choose sizes and a common law within $1/s$ of the supremum at each $s$, then apply the subsequence analysis. The construction with sizes $n,n^2$ gives the matching lower limit. This is the proposed argument under review.

## Finite example

Take $n=100$, $m=10000$. Each draw independently takes the values $-1,0,1$ with probabilities $0.001,0.998,0.001$. The proposed rejection probability is **at least 0.147539812**, or **14.7539812%**.

Let $u,v$ count low and high observations overall and $i,j$ count them in the smaller group. The three centered doubled ranks are $u-N$, $u-v$ and $N-v$. Thus

$$
S=n(u-v)-i(N-v)+j(N-u),\qquad
\sigma^2=\frac{nm}{3N(N-1)}\left[N^3-u^3-v^3-(N-u-v)^3\right].
$$

The script requires $\sigma>0$ and $|S|-1>1.95996399\,\sigma$ for a sufficient rejection. It counts only outcomes with at most four extremes in the smaller group and at most 60 in the larger group. For a group of size $M$ with cutoff $L$, the integer weight for $k\le L$ extremes of which $i$ are low is

$$\binom{M}{k}\binom{k}{i}998^{L-k}.$$

Summing over $i$ gives a factor $2^k$. From $k=L$ onward, the ratio between successive total weights is at most $2(M-L)/[998(L+1)]$. A geometric series bounds the omitted normalizer above. Combining retained rejecting weights with the two upper normalizers and rounding down gives the lower bound. It does not estimate the frequency of such laws in applications.

## Reproduce and review

From this directory run the following with Python 3.10 or newer, assertions enabled and no third-party packages.

```sh
python -B verify.py
python -B imbalance.py
```

[verify.py](verify.py) establishes the rational bracket $1.95996398<z<1.95996399$ used by [imbalance.py](imbalance.py). The latter checks the proposed constant using alternating bounds on $e^{-r}$ and terms through $j=8$ of $I(r)$, with twice the first omitted term bounding the remainder. It should report the interval above, 147539812 billionths for the finite lower bound, and box counts 2,741 and 2,853. A zero printed as the last band’s upper count means infinity. Do not disable assertions with `-O` or `-OO`.

The finite calculations do not prove the subsequence arguments. Other significance levels, finite universal upper bounds, correlated observations and floating-point behavior require separate work. For [related work and open priority questions](README.md#where-the-argument-may-overlap-earlier-work), see the overview. Scrutiny of threshold atoms, the sparse reductions and the coverage of the parameter boxes is particularly welcome.
