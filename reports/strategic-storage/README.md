[← Analytical reports](../README.md#analytical-results-and-their-limits) · Power and markets

# How much can a profit-seeking battery save?

**With cubic prices and two demand levels, the sharp lower bound on the share of a planner's cost savings is 175/256, about 68.36%.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Worst-case fraction of the planner's cost savings. It falls from 75 percent at degree one to 68.36 percent at degree three and approaches 63.21 percent for very large degrees."></picture>

## The question

A battery moves energy from cheap hours to expensive ones. Its owner maximizes trading profit. A planner would use it to minimize generation costs. How much of the planner's savings can the market lose?

[Jiang, Nie and Skoulakis](https://arxiv.org/pdf/2602.19660v3#page=12) gave a family of examples and asked if any two-level demand could do worse. They had answered the question for linear and quadratic prices.

## The answer

The examples are sharp for every positive integer power of the load. They are also sharp for every real exponent at least two. As the exponent grows, the worst-case fraction of savings retained approaches $1-1/e$, about 63.21%. The proof covers ties among profit-maximizing policies.

The denominator matters. This compares **reductions in cost** against the no-storage case. It gives no percentage for total electricity bills. The model has one battery, deterministic demand and no further restrictions on capacity or charging power. It supplies no field estimate.

## Evidence and limits

The two AI judges rated the original claim new and scored its impact at 4 and 3 out of 10. An independent AI referee supplied a bound covering previously missed noninteger degrees and clarified an endpoint. The [proof](proof.md) includes those repairs. Priority remains open and there has been no human peer review.

- [Exact statement and prior work](claim.md)
- [Independent referee report](outside_check.md)
- [Checking script](verify.py)

Run `python -m pip install sympy==1.14.0 mpmath==1.3.0` and `python verify.py` with Python 3.12. The script checks identities and curvature inequalities. It also tests 336 stationary points at high precision. Only the analytic argument covers every maximizer and every degree in the stated range.
