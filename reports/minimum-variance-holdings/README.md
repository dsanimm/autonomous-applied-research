[← Applied research](../../README.md) · [Report index](../README.md)

# How many assets get positive weight?

**The shape of the factor exposures controls how quickly the number held grows.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Growth exponent · three factors. Uniquely exposed vertex 0.2500, Smooth positive curvature 0.3333, Interior of flat face 0.5000. Asymptotic powers of asset count · constants depend on the model"></picture>

For long-only minimum variance with positive exposure to a factor combination, the count grows as a power of the number of assets. The relevant shape is the boundary near the exposure with least factor variance. With three factors the exponents below range from one quarter to one half.

## Limits

The result assumes independent draws from a compact convex body away from zero, density bounded above and below, positive definite factor covariance and bounded positive diagonal specific risk bounded away from zero. It does not predict the holdings of actual funds.



## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
