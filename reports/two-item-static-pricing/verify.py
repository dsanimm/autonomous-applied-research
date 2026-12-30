"""Check the two-item separation by direct binomial summation and ball arithmetic.

Run with Python 3.12 and python-flint 0.9.0. See proof.md for the one-root
argument and the analytic reduction for k >= 5000. No input is trusted as
a root or a bound. Every test requires disjoint ball enclosures.
"""

import json
from pathlib import Path

from flint import arb, ctx

ctx.prec = 128
K = 5000


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def poisson(n, rate):
    """Return p_(n-1), F_(n-1) and the expected capped fraction."""
    p = (-rate).exp() * rate ** (n - 1) / arb.fac_ui(n - 1)
    F = rate.gamma_upper(n, regularized=1)
    mu = 1 - (1 - rate / n) * F - (rate / n) * p
    return p, F, mu


def two_items(k, t):
    # Accumulate the original definition at rate 2t. Up to k-1 the
    # binomial survival probability q is 1. At i it loses C(i-1,k-1)/2^i.
    rate = 2 * t
    p, delta, _ = poisson(k, rate)
    q, loss = arb(1), arb(2) ** (-k)
    for i in range(k, 2 * k):
        q -= loss
        p *= rate / i
        delta += p * q
        loss *= arb(i) / (2 * (i - k + 1))
    check(q.contains(arb(1) / 2), f"binomial symmetry, k={k}")
    p1, F1, _ = poisson(k, t)
    p2, F2, mu = poisson(2 * k, rate)
    df4 = F2 / k - p1 * F1 - p2
    return mu, delta, df4


def finite_cases():
    rows = json.loads(Path(__file__).with_name("cert_hints.json").read_text(encoding="utf8"),
                      parse_float=str)
    check(len(rows) == K - 2, "wrong number of rows")
    smallest = None
    for k, (index, upper, lower_half) in enumerate(rows, 2):
        b, t = arb(upper), arb(lower_half)
        check(index == k and b > 0 and t > 0, f"invalid hint for k={k}")
        _, delta, mu = poisson(k, b)
        hm, hd, df4 = two_items(k, t)
        check(mu > delta and hm < hd and df4 < 0, f"crossing or derivative at k={k}")
        gap = delta - hd
        check(gap > arb("0.00009314"), f"separation at k={k}")
        if smallest is None or gap < smallest[1]:
            smallest = k, gap
        if k in (2, 3, 5, 10, 25, 50, 100, 500, 1000, 2000, 3000, 4000, 4999):
            print(f"k={k}, lower-bound expression {gap.str(14)}")
    print(f"All {K-2} finite cases passed. Smallest computed expression at k={smallest[0]}.")


def lower_sum(f, a, b, n):
    # Both integrands used below are decreasing on the indicated intervals.
    h = (b - a) / n
    return h * sum(f(a + i * h) for i in range(1, n + 1))


def tail():
    c, root, pi = arb("1.85"), arb(K).sqrt(), arb.pi()
    A = 1 - c / root
    normal = lower_sum(lambda x: (-x * x / 2).exp(), c / A.sqrt(), c + arb("1.5"), 200)
    lhs = (-arb(1) / (12 * K)).exp() * (A / (1 + arb("1.5") / root)).sqrt()
    lhs *= normal / (2 * pi).sqrt()
    rhs = (c + (c * c + 1).sqrt()) / (2 * root)
    check(lhs > arb("0.029066") and rhs < arb("0.027952"), "one-item crossing")

    eps = (-c * c / 2).exp() / (c * (2 * pi).sqrt())
    F = 1 - (-c * c).exp() / (2 * c * pi.sqrt())
    ratio = (2 / pi).sqrt() * (-c * c / 2).exp()
    cup = (1 + ratio) / (c * F)
    gamma = 1 / (1 - 2 / root)
    clo = lower_sum(lambda x: (-gamma * (x*x + x/c)).exp(), 1/root, arb(2), 400)
    check(eps / (c * root * F) < arb("0.000300"), "step size")
    check(cup < arb("0.621542") and clo > arb("0.639981"), "two-item crossing")

    w = arb("0.8") / (c * root)
    slack = (-arb("0.8")).exp() + 2 * (-arb("1.6")).exp()
    slope = (-arb("0.8") - arb("0.64") / (c*c)).exp() * c*c * (1-eps)**2
    check(w < arb("0.5") and slack < arb("0.853123") and 1 - 1/(c*root) > arb("0.992355"),
          "stationary point bracket")
    check(slope > arb("1.17810"), "derivative sign")
    print(f"All tail inequalities passed for K={K}.")


if __name__ == "__main__":
    tail()
    finite_cases()
