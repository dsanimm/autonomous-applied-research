[← Applied research](../../README.md) · [Report index](../README.md)

# When two channels identify soil moisture

**A bound on canopy transmission rules out a second exact moisture solution.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Warm canopy · two numerical roots. Transmissivity 0.300 0.0300, Transmissivity 0.2765 0.0523. Volumetric moisture fraction · canopy 6 K warmer · model example"></picture>

In a dual-polarization tau–omega model, two solutions must have transmissivities whose sum lies below a specific threshold. One solution at or above it is therefore unique. The threshold depends on roughness, albedo and the temperature ratio. It vanishes for smooth soil under the stated conditions.

## Limits

Both channels must share their prescribed parameters. The effective albedo must be nonnegative. A real permittivity must increase strictly above the stated cutoff, and lossy soil needs two ratio tests. A warmer canopy can break uniqueness. Even a unique inversion can be sensitive to noise.



## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
