[← Applied research](../../README.md) · [Report index](../README.md)

# When neighboring training errors agree

**Excluding clusters helped mainly when faults were injected in clusters.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Mean standardized RMSE · lower is better. Cluster method · faults 0.7806, Pointwise fit · faults 1.0658, Cluster method · clean 0.5378, Ordinary GP · clean 0.4545. Five datasets · five seeds · clean and fault panels shown separately"></picture>

Nearby errors can hide one another. Holding out overlapping neighborhoods reduced mean standardized test RMSE by 26.76% versus a pointwise graduated nonconvex fit on five synthetic fault types. Clustered shifts supplied 98.73% of the net gain.

## Limits

A Student-t fit won on random and high-leverage shifts. Clean error rose 18.33% versus ordinary GP regression. The detector and injector shared a distance geometry and the study used clean training scales. The local minus-sign IMQ variants do not represent the published plus-sign predictor.

The public check recalculates selected comparisons from archived model outputs. It does not rerun the original experiment. The manuscript describes the design and additional diagnostics, including checks that require the original inputs.

## Evidence

[Reported comparison](claim.md) · [Paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [References](references.bib) · [Outside check](outside_check.md) · [Saved scores](scores.json) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and the Python standard library. The script checks selected calculations. Human review and priority remain open.
