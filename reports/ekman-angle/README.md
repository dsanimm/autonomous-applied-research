[← Applied research](../../README.md) · [Report index](../README.md)

# How far the surface current can turn

**Two layers reach the extreme angles allowed by monotone mixing at fixed contrast.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Decreasing mixing · maximum angle. Constant 45.00, Contrast 2 51.35, Contrast 10 64.61, Contrast 100 77.43. Degrees from the wind stress · contrast is maximum over minimum"></picture>

In the steady deep Ekman model, mixing that never increases with depth forces the deflection above 43.403°. Mixing that never decreases keeps it below 46.597°. The bounds are rounded outward. The opposite endpoints can lie much farther from 45°.

## Limits

The proof assumes positive viscosity with locally bounded reciprocal and decay of stress and current. Waves, varying wind and arbitrary seabed conditions fall outside the result. Earlier work already calculated the two-layer oscillation.



## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
