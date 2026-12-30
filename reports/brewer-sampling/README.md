[← Applied research](../../README.md) · [Report index](../README.md)

# Positive correlation in Brewer sampling

**Even with exactly three places, choosing one unit can make another more likely.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Five inclusion probabilities. Unit A 0.99, Unit B 0.99, Each of C, D and E 0.34. Three places · the two high-probability units move together slightly"></picture>

For probabilities strictly between zero and one that sum to n, negative association holds for every input exactly when n ≤ 2 or just one population unit is omitted. With three draws from five, the two 0.99 units below have covariance 70282971/633506290000, about 0.000111.

## Limits

The result breaks a termwise argument about variance estimation. It does not exhibit a negative estimate or invalidate concentration bounds proved by other methods. The check enumerates all 60 ordered samples in the example.



## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
