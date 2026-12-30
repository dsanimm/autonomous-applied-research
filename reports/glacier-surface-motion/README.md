[← Applied research](../../README.md) · [Report index](../README.md)

# When glacier surface motion reverses sign

**A short ripple in a converging flow can defeat a proposed monotonicity inequality.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Fine mesh · synthetic 210 m section. Flat · 4.5 m wave · 10 µm -0.00534, Tilt 0.001 · same wave 52.47067, Flat · amplitude 1 cm 1835.87865, Flat · 18 m wave · 10 µm 0.01075. Pairing rate per year · signed values, no field inference"></picture>

For every 0 < ε < 1 and finite η₀ > 0, a C¹ bed constant on an open ball admits two ice surfaces with a negative regularized pairing. The pair can depend on the parameters. The proof uses no slip, regularized Glen flow with n = 3 and μ₀ > 0, and a flat surface patch where the stabilizing term is fourth order in ripple amplitude. The adverse transport term is second order.

## Limits

The sign is unconditional within this model. Its implication for [Bueler v4, Conjecture 4.2](https://arxiv.org/pdf/2408.06470v4#page=13) **assumes Conjecture 3.2 at r = 4 in two horizontal dimensions**. A vertical section gives an analogue. Bare-bed comparisons, beds without a flat patch and uniqueness of the original step remain open. The diffusion bound excludes the simulated taper. The alternative proves one modified step on fixed old ice only.

The [analysis](analysis.md) details the edge argument and pressure correction. The [diffusion estimate](diffusion.md) requires a strain bound and a margin slope no larger than min(0.05, 0.32√m) under the hypotheses in the proof. The simulated taper reaches 0.15645. The [modified operators](stabilization.md) have different guarantees. The value β = 1 separates strict leading signs only.

Only the flat 210 m profile at 4.5 m wavelength and 10 µm amplitude passed the [synthetic screen](physical.md). The 180 m case missed the speed criterion. A 0.001 tilt, 1 cm amplitude or 18 m wave reversed the sign. The [saved rows](section.json) are conditional numerical evidence with zero audits. The verifier tests baseline examples and checks algebra on the saved rows. It does not repeat the entire batch or establish field instability.

## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py) · [Paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [Prior work](prior.md)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy, SciPy and SymPy. The script checks selected calculations. Human review and priority remain open.
