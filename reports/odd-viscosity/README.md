[← Applied research](../../README.md) · [Report index](../README.md)

# A stability bound for rotating cylinders

**Odd viscosity must clear a calculable threshold to destabilize axisymmetric flow.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Upper endpoint of the guaranteed interval. α = 0.04 0.4167, α = 0.25 1.3333, α = 4 1.3333, α = 25 0.4167. Dimensionless abs(νₒ) / (4ν) · equal-speed case excluded"></picture>

Consider same-sense rotation with no slip and angular-speed ratio μ above the squared radius ratio η². Write α = (μ − η²)/(1 − η²). If abs(νₒ)/(4ν) ≤ 2√α/abs(1 − α), no axisymmetric mode grows at any speed. Equal angular velocities are stable for every ratio.

## Limits

Sharpness concerns the constant-coefficient narrow-gap limit with opposite-sign odd viscosity. Neither finite-gap sharpness nor stability against disturbances that vary around the axis follows. Numerical checks cannot exclude missed modes.



## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
