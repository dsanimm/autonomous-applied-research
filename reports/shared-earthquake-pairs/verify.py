"""Exhaustive rank check for the continuous, zero-margin pair-count formulas.

Run with Python 3.10 or newer. Standard library only. This checks ranks and
counts, not normal limits, finite-sample estimator variances or field data.
"""

from fractions import Fraction
from itertools import permutations
from math import factorial


def check(test, message):
    if not test:
        raise AssertionError(message)


def direct(ranks):
    hits = [0] * len(ranks)
    for i, earlier in enumerate(ranks):
        for k in range(i + 1, len(ranks)):
            if ranks[k] > earlier:
                hits[k] += 1
                break
    return hits


def record_scan(ranks):
    # The still-open previous magnitudes decrease from bottom to top.
    stack = []
    hits = []
    for mark in ranks:
        count = 0
        while stack and stack[-1] < mark:
            stack.pop()
            count += 1
        hits.append(count)
        stack.append(mark)
    return hits


def theory(n):
    harmonic = [Fraction()]
    for i in range(1, n + 1):
        harmonic.append(harmonic[-1] + Fraction(1, i))
    a = n - harmonic[n]
    k = Fraction(n - 1, 2)
    q = a + 2 * sum((n - r) * harmonic[r-1] / (r * (r + 1))
                    for r in range(2, n))
    return a, k, q


def enumerate_counts(n):
    a = k = q = 0
    for ranks in permutations(range(n)):
        counts = direct(ranks)
        check(record_scan(ranks) == counts, ("direct and stack disagree", ranks))
        adjacent = sum(y > x for x, y in zip(ranks, ranks[1:]))
        check(adjacent == sum(c > 0 for c in counts), ("wrong endpoints", ranks))
        a += sum(counts)
        k += adjacent
        q += sum(c*c for c in counts)
    return tuple(Fraction(v, factorial(n)) for v in (a, k, q))


if __name__ == "__main__":
    check(direct([45, 33, 20, 50]) == [0, 0, 0, 3], "common endpoint")
    check(direct([1, 2, 3, 4]) == [0, 1, 1, 1], "separate endpoints")
    check(direct([4, 3, 2, 1]) == [0, 0, 0, 0], "no pairs")
    print("N  permutations  E[A]  E[K]  E[Q]")
    for n in range(1, 9):
        empirical = enumerate_counts(n)
        check(empirical == theory(n), (n, empirical, theory(n)))
        print(n, factorial(n), *empirical)
    print("All 46,233 orderings passed the exact count checks.")
