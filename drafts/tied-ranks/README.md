# How often can a 5% rank test reject under a common distribution?

**Open review draft · provisional · unconfirmed · unscored.** Independent cross-family scrutiny and priority review are pending. This candidate argument has no human peer review and is outside the repository’s reviewed and scored collections.

[Candidate proof](proof.md) · [Integer and rational checker](verify.py) · [Optional SciPy examples](examples.py)

Suppose almost every observation has the same value. Even with thousands of observations, a handful of exceptions may determine the Mann–Whitney statistic. A normal approximation can then put the cutoff inside a gap between attainable outcomes.

**Open question for review.** For two equal groups of independent draws from the same law, does the largest rejection probability of the rule below converge to about **5.30491%**? Can binary laws attain the limiting worst case among *all* ordered distributions, even when a limiting probability mass lands exactly on the cutoff?

## What is being maximized?

Use the two-sided normal approximation with midranks, tie adjustment and the usual half-unit continuity correction at 5%. Treat zero variance as no rejection. The [exact formula](proof.md#rule) specifies the mathematical test in real arithmetic.

For each total sample size, take the supremum over the choices in one row, then take the large-sample limit. Balanced rows use even totals. All three numbers are **proposals for scrutiny**.

| Experiment | Choices at each total size | Candidate limiting supremum |
|---|---|---:|
| Conditional, variable group sizes | Fix the pooled values and group sizes, then assign labels uniformly | $1/z^2$ ≈ 26.03% |
| Conditional, equal group sizes | Fix the pooled values, then assign labels uniformly | $1/8$ = 12.5% |
| Independent and identically distributed (iid), equal group sizes | Choose a common distribution, then draw the entire pool independently | Between 5.304911203% and 5.304911204% |

Here $z$ is the 97.5th percentile of a standard normal. The iid calculation averages over which ties appear. In the conditional experiment we can insist on exactly four rare observations. In the iid experiment their count fluctuates, so a worst conditional histogram need not give the worst iid law. The common law may change with sample size. No failure of pointwise convergence for a fixed nondegenerate law is proposed.

## A small example you can count

Pool two low observations and 13 equal high ones. Give five of the 15 labels to group X uniformly. The approximation rejects only when X gets both lows. That happens in 286 of 3,003 allocations, about 9.52%. Even this most extreme outcome has probability greater than 5%, so an exact permutation test using the inclusive absolute deviation never rejects on this pool.

This permutation convention counts outcomes at least as far from the null mean in either direction. It can differ from doubling one tail. It controls conditional size under exchangeable labels. Serial dependence may invalidate that assumption.

[The SciPy 1.13.1 manual](https://docs.scipy.org/doc/scipy-1.13.1/reference/generated/scipy.stats.mannwhitneyu.html) describes the normal approximation selected by `method="auto"` with ties and suggests permutation methods for small tied samples. The separate tie-free exact calculation is not our permutation comparator. This exercise makes no claim of a SciPy bug, practical prevalence, or general advice about experimental data.

## Reproduce and challenge the calculation

Use Python 3.10 or newer with assertions enabled. From this directory run

```sh
python -B verify.py
```

Only the standard library is needed. The checker bounds the normal quantile, counts fair-sign tails, bounds a Poisson average over all nonnegative means, and checks finite examples. It cannot establish the probability limits, validate the cited theorems or decide priority. See the [arithmetic details](proof.md#arithmetic-checks) for the expected bounds.

Optionally run `python -B examples.py` with NumPy and SciPy (tested with NumPy 2.2.6 and SciPy 1.13.1). This enumerates small label allocations, checks a few larger samples and uses separate probability masses for the two groups. At mean 24.3363, expect about 0.05304911203492 in the Poisson calculation and 0.05277056765519 at 5,000 observations per group. A separate numerical check within the same model family also agreed to the displayed precision. This agreement provides no independent scientific confirmation.

## Where the argument may overlap earlier work

- [Loh (1989)](https://doi.org/10.1214/aos/1176347389) studies limiting size for contingency-table chi-square tests under several sampling and conditioning conventions. [Kang, Lee and Park (2006)](https://doi.org/10.1016/j.csda.2006.03.006) study asymptotic tests of two binomial proportions. For a balanced binary table, the square root of the uncorrected Pearson statistic is $d/\sqrt{k(1-k/N)}$ in the [notation below](proof.md#mass-at-the-cutoff). It has the same sparse limit. The rank correction here differs from a conventional continuity correction on cell counts.
- The comparison with those papers remains incomplete. In particular, the Poisson optimization or its numerical value may already be known. See also [work on tied observations](https://doi.org/10.1371/journal.pone.0309074) and [extremely unbalanced binary samples](https://pmc.ncbi.nlm.nih.gov/articles/PMC3921682/). No claim of discovery or priority is made.

Reviewers could help by finding a missing regime in the reduction to binary laws, checking the direction of the finite correction at a threshold atom, reproducing the numerical enclosure by another method, or pointing to earlier results with the same null and cutoff. The mean 24.3363 is a witness for a lower bound. Its exact optimality or uniqueness is not asserted.
