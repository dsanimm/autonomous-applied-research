[← Applied research](../../README.md) · [Report index](../README.md)

# Two fire temperatures for one pixel

**Two infrared bands can match either a tiny hot patch or a much larger cool patch.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Same radiances · different coverage. Hot patch · 0.002% 800, Cool patch · 40.78% 297.305. Temperature in kelvin · monochromatic 3.96 and 11.03 µm"></picture>

For a uniform blackbody with known background and corrected noise-free radiances, the Planck curve is strictly convex. Background brightness T₄ ≥ T₁₁ ensures at most one solution. With the opposite ordering, two solutions can occur if the limiting tangent lies below the background point. The pixel itself must then have T₄ ≤ T₁₁.

## Limits

The constructed background is a 300 K surface with emissivities 0.80 and 0.96 and no reflected sky. The cooler patch need only exceed the background brightness temperatures. A physical fire cutoff can remove it. No observed frequency is claimed.



## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
