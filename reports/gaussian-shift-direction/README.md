[← Applied research](../../README.md) · [Report index](../README.md)

# Which direction is worst for a Gaussian shift?

**For a circular boundary, moving along the larger spread can give a smaller chance of missing the circle.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Outside probability · a = 1, b = 0.2. Major axis 0.4420, Diagonal 0.4653, Minor axis 0.5788. Shift length 1 · circle radius 1.2 · numerical integration"></picture>

Shift a centered planar Gaussian by a fixed length T independently of the noise. Let a ≥ b > 0 be its principal standard deviations. If the squared radius is at least T² + 4a², the major axis maximizes the outside probability. With unequal axes it minimizes it when T reaches or exceeds the radius.

## Limits

The figure is a counterexample between those ranges. The risk test is sufficient for individual terms under the stated model. It does not validate a satellite system, its fault probabilities or an entire reference equation.



## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
