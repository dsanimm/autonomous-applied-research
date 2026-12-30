[← Applied reports](../README.md#analytical-results-and-their-limits) · Statistical seismology

# When twice as many differences give a less precise estimate

In a simple model of earthquake magnitudes, matching each event to the next larger event gives about twice as many usable differences as keeping only increases between neighbors. Yet the resulting estimate has a **50% larger variance in its limiting normal distribution**.

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="For magnitudes 4.5, 3.3, 2.0 and 5.0, three next-larger pairs share event four. The adjacent rule has just one pair, from event three to event four."></picture>

Consider magnitudes 4.5, 3.3, 2.0 and 5.0 in that order. The last value appears in all three next-larger differences. Changing it moves all three differences together. Counting pairs alone misses this dependence.

## What to count

For each event count the pairs ending there. Add the counts to obtain $A$ and add their squares to obtain $Q$. In the example $A=3$ and $Q=9$. When estimating the exponential rate $\beta$ with next-larger pairs, the large-sample standard error scales as $\widehat\beta\sqrt Q/A$.

| Rule | Pairs per event in the limit | Leading relative standard error |
|---|---:|---:|
| Adjacent increases | 1/2 | $\sqrt{2/N}$ |
| First later increase | 1 | $\sqrt{3/N}$ |

The calculation assumes a complete sequence of $N$ independent magnitudes whose excesses above a fixed threshold follow the same continuous exponential distribution. It uses no minimum jump size, spatial restriction or lag limit.

The broader study failed its evaluation. In both real catalogues tested, the mean standardized difference between estimates fell outside the specified tolerance. This model calculation cannot establish which method performs better in the field. It carries no new score or benchmark credit. Priority and human review remain open.

## Evidence

- [Statement, scope and earlier work](claim.md)
- [Proof from conditional second moments and record counts](proof.md)
- [What the original study got wrong and what survived review](outside_check.md)
- [Exact counting check](verify.py)

Run `python verify.py` with Python 3.10 or newer. It needs only the standard library. Two ways of matching events agree on all 46,233 orderings of lengths one through eight, and the mean counts match the finite formulas exactly.
