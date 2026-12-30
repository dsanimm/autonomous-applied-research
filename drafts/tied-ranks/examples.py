"""Optional floating-point illustrations for the tied-rank open review draft.

Tested with SciPy 1.13.1. For the rational bounds run verify.py instead.
"""
from itertools import combinations
from math import comb, fsum

import numpy as np
import scipy
from scipy.stats import binom, mannwhitneyu, norm, poisson


def small_pools(n):
    """Every choice of n labels, with two low readings in a pool of 3n."""
    total = 3*n
    x = np.array(list(combinations(range(total), n)))
    mask = np.ones((len(x), total), dtype=bool)
    mask[np.arange(len(x))[:, None], x] = False
    y = np.where(mask)[1].reshape(len(x), -1)
    for values in (np.arange(total), np.ones(total), (np.arange(total) >= 2).astype(int)):
        u, p = mannwhitneyu(values[x], values[y], method="auto", axis=1)
        # Count the absolute-deviation permutation tail directly from all U's.
        deviation = np.abs(2*u - n*(total-n)).astype(int)
        counts = np.bincount(deviation)
        exact = 20*np.cumsum(counts[::-1])[::-1][deviation] <= len(x)
        reject = p <= 0.05
        assert 20*exact.sum() <= len(x)
        if np.unique(values).size != 2:
            assert np.array_equal(reject, exact)
            continue
        assert not exact.any()
        assert np.array_equal(reject, (x < 2).sum(axis=1) == 2)
        assert reject.sum() == comb(total-2, n-2)
        print("two lows", n, 2*n, "auto", reject.sum(), "/", len(x),
              "exact", exact.sum(), "minimum p", p.min())


def sparse_cases():
    for n in (12, 13, 100, 1000):
        m = 4*n
        left = mannwhitneyu([0]+[1]*(n-1), [1]*m).pvalue
        right = mannwhitneyu([1]*n, [0]+[1]*(m-1)).pvalue
        assert (left <= .05) == (n >= 13) and right > .05
        print("one low", n, m, "p by location", left, right)
    for n in (153, 154):
        p = mannwhitneyu([0]+[1]*(n-1), [2]+[1]*(999-n)).pvalue
        assert (p <= .05) == (n == 153)
        print("split extremes", n, 1000-n, "p", p)


def iid_examples():
    # Count x and y rare observations separately by numerical probability masses.
    # Discard counts >100 in either group. This is a diagnostic, not an enclosure.
    rare_mean = 24.3363
    n = 5000
    x, y = np.indices((101, 101))
    k = x+y
    d = np.abs(x-y)
    z = norm.ppf(.975)
    keep_limit = (k > 0) & (d >= z*np.sqrt(k))
    keep_finite = (k > 0) & (d-1/n >= z*np.sqrt(k*(2*n-k)/(2*n-1)))
    for label, law, reject in (
        ("Poisson at 24.3363", poisson(rare_mean/2), keep_limit),
        ("finite iid at N=10000", binom(n, rare_mean/(2*n)), keep_finite),
    ):
        mass = law.pmf(np.arange(101))
        value = fsum(np.outer(mass, mass)[reject])
        expected = 0.05304911203492 if label.startswith("Poisson") else 0.05277056765519
        assert abs(value - expected) < 1e-12
        print(label, value)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print("SciPy", scipy.__version__, "NumPy", np.__version__)
    for size in (5, 6):
        small_pools(size)
    sparse_cases()
    iid_examples()
