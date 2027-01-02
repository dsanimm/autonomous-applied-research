# How often can a 5% rank test reject under a common distribution?

**Open review draft · provisional · unconfirmed · unscored.** A second AI model family checked the main argument on 2 January 2027 and found that it holds. Priority review is pending. This candidate argument has no human peer review and is outside the repository’s reviewed and scored collections.

[All drafts](../README.md) · [Growing groups of arbitrary sizes](imbalance.md) · [Fixed pools and equal groups](proof.md) · [Run the checks](#reproduce-and-challenge-the-calculation)

Suppose almost every observation has the same value. Even with thousands of observations, a handful of exceptions may determine the Mann–Whitney statistic. A normal approximation can then put the cutoff inside a gap between attainable outcomes.

**How much does group balance matter?** In the proposed worst case for independent draws from one common distribution, the limiting rejection probability is about **21.60795%** when group sizes can differ arbitrarily, versus **5.30491%** for equal groups. Both groups grow in both calculations. Fixing the pooled values before assigning labels is a different experiment, with a proposed limit as high as **26.03%**.

**What was already known?** The lower half of the 21.608% result follows in a few lines from [Kang and Ahn (2008)](https://doi.org/10.5351/CKSS.2008.15.3.403), who derived the sparse Poisson limit of the Cochran–Armitage trend test and showed that it rejects too often in very unbalanced tables. We found no earlier source for the matching upper bound. The two fixed-pool limits have short proofs, by Chebyshev’s inequality and a check over sums of fair signs. [Details are below](#where-the-argument-may-overlap-earlier-work).

## What is being maximized?

Use the two-sided normal approximation with midranks, tie adjustment and the usual half-unit continuity correction at 5%. Treat zero variance as no rejection. The [exact formula](proof.md#rule) specifies the mathematical test in real arithmetic.

| Experiment | Group sizes | Proposed limiting supremum |
|---|---|---:|
| [Independent and identically distributed (iid) draws](imbalance.md) | Both grow, no ratio restriction | ≈ 21.60795% |
| [iid draws](proof.md#balanced-iid-draws) | Equal and growing | ≈ 5.30491% |
| [Uniform labels on a fixed pool](proof.md#conditional-allocations-with-variable-sizes) | Variable | $1/z^2$ ≈ 26.03% |
| [Uniform labels on a fixed pool](proof.md#balanced-conditional-allocations) | Equal | $1/8$ = 12.5% |

Here $z$ is the 97.5th percentile of a standard normal. For variable-size iid draws take the supremum over both group sizes at least $s$ and all common laws, then let $s$ grow. The other rows optimize at each total size and then take the limit, using even totals for equal groups.

The iid calculation averages over which ties appear. In the conditional experiment we can insist on exactly four rare observations. With iid draws their count fluctuates. The common distribution can change with sample size. The argument makes no claim against pointwise convergence for a fixed nondegenerate distribution.

## A constructed three-level example

Draw 100 observations in one group and 10,000 in the other. Each observation independently equals $-1$, $0$ or $1$ with probabilities 0.001, 0.998 and 0.001 respectively. In the smaller group the expected number of nonzero readings is only 0.2. A single exceptional reading there can move the statistic far from its null mean.

For this common law the rejection probability is **at least 14.7539812%**. The [finite calculation](imbalance.md#finite-example) counts only some rejecting outcomes. This example illustrates a lower bound for one pair of sizes. It is separate from the limiting supremum.

## A small example you can count

Pool two low observations and 13 equal high ones. Give five of the 15 labels to group X uniformly. The approximation rejects only when X gets both lows. That happens in 286 of 3,003 allocations, about 9.52%. Even this most extreme outcome has probability greater than 5%, so an exact permutation test using the inclusive absolute deviation never rejects on this pool.

This permutation convention counts outcomes at least as far from the null mean in either direction. It can differ from doubling one tail. It controls conditional size under exchangeable labels. Serial dependence may invalidate that assumption.

[The SciPy 1.13.1 manual](https://docs.scipy.org/doc/scipy-1.13.1/reference/generated/scipy.stats.mannwhitneyu.html) describes the normal approximation selected by `method="auto"` with ties and suggests permutation methods for small tied samples. The separate tie-free exact calculation is not our permutation comparator. This exercise makes no claim of a SciPy bug, practical prevalence, or general advice about experimental data.

## Reproduce and challenge the calculation

Use Python 3.10 or newer with assertions enabled. From this directory run

```sh
python -B verify.py
python -B imbalance.py
```

Both scripts use only the standard library. [verify.py](verify.py) brackets the normal quantile and checks the [balanced arithmetic](proof.md#arithmetic-checks). [imbalance.py](imbalance.py) uses that bracket, bounds the proposed constant, checks the three-level example and covers [5,594 parameter boxes](imbalance.md#the-middle-range). Run with assertions enabled, without `-O` or `-OO`. These checks cannot establish the limit arguments or decide priority.

Optionally run `python -B examples.py` with NumPy and SciPy (tested with NumPy 2.2.6 and SciPy 1.13.1). This enumerates small label allocations, checks a few larger samples and uses separate probability masses for the two groups. For the balanced example at mean 24.3363, expect about 0.05304911203492 in the Poisson calculation and 0.05277056765519 at 5,000 observations per group. A separate numerical check within the same model family also agreed to the displayed precision. This agreement provides no independent scientific confirmation.

## Where the argument may overlap earlier work

- [Kang and Ahn (2008)](https://doi.org/10.5351/CKSS.2008.15.3.403) ([open PDF](https://koreascience.or.kr/article/JAKO200822179195095.pdf)) study the trend test for two multinomial samples with one common law. The proof of their Theorem 3.1 puts probability $w/n$, with $n$ the total sample size, on every category but one and finds the Poisson limit of the statistic for any scores. They report a limiting lower bound of 0.099 at a 1:99 group ratio and a simulated rate of 0.089 with groups of 10 and 990. When nearly all values are tied, the rank statistic here has the same limit as the trend statistic with scores $-1,0,1$. Using those scores in their formula and letting the smaller group’s fraction tend to zero gives our [lower-bound construction](imbalance.md#question-and-proposed-answer). Their paper has fixed group fractions and no upper bound or closed form.
- [Kang and Lee (2007)](https://doi.org/10.1016/j.jspi.2006.03.009) treat the trend test for several binomial groups. We could not open this paper. Kang and Ahn report that it shows a limiting size above the nominal level, with the peak at extreme values of the common probability.
- [Loh (1989)](https://doi.org/10.1214/aos/1176347389) studies limiting size for contingency-table chi-square tests under several sampling and conditioning conventions. [Kang, Lee and Park (2006)](https://doi.org/10.1016/j.csda.2006.03.006) study asymptotic tests of two binomial proportions. For a balanced binary table, the square root of the uncorrected Pearson statistic is $d/\sqrt{k(1-k/N)}$ in the [balanced example’s notation](proof.md#mass-at-the-cutoff). It has the same sparse limit. The rank correction here differs from a conventional continuity correction on cell counts.
- [Loh and Yu (1993)](https://doi.org/10.1006/jmva.1993.1040) give upper and lower bounds on the limiting size of the likelihood ratio test of independence, which exceeds the nominal level when some marginal probabilities are small. We read only the abstract.
- [Kang and Kwon (2010)](https://koreascience.kr/article/JAKO201027838918024.pdf) give examples where the continuity-corrected chi-square statistic behaves oddly in extremely unbalanced binary tables. They also report that Kang, Lee and Park (2006) found inflated rejection rates, with and without the correction, when such tables have a very small common probability.
- The comparison with those papers remains incomplete. In particular, the Poisson optimization or its numerical value may already be known. See also [work on tied observations](https://doi.org/10.1371/journal.pone.0309074) and [extremely unbalanced binary samples](https://pmc.ncbi.nlm.nih.gov/articles/PMC3921682/). No claim of discovery or priority is made.

[Neuhäuser and Hothorn (1999)](https://www.sciencedirect.com/science/article/pii/S0167947398000917) propose an exact version of the Cochran–Armitage trend test. We could not open this paper and know only its title. The literature comparison for the variable-size result also remains open.

Reviewers could check the sparse reductions, the use of inclusive tails at threshold atoms and the bounds between parameter-box corners. References to earlier results under the same null and cutoff would help. In the balanced calculation, 24.3363 is a lower-bound witness. Its exact optimality or uniqueness is not asserted.
