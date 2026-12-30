[← Applied research](../../README.md) · [Report index](../README.md)

# When resetting stakes less often helps

**The answer depends on whether winnings ride, the allowable positions and risk aversion.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Risk aversion 2 · winnings ride. Two periods · upper bound 0.1438, Three periods · lower bound 0.1789. Log certainty equivalent per period · gross return 100 or 0.01"></picture>

With fixed currency stakes and bounded independent identically distributed rounds, the best log certainty equivalent per round cannot increase with block length for positive constant relative risk aversion. When holdings ride, long-only with cash, the boundary is logarithmic utility. Above that risk aversion, three periods can beat two.

## Limits

With log utility, at least three assets and any positive short allowance can also permit reversals. The model tests solvency at block end only. Examples rely on extreme outcomes. The earlier single-risky-asset log ordering is background. These are comparisons in idealized markets.



## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
