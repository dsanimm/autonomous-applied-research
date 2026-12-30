[← Applied research](../../README.md) · [Report index](../README.md)

# Distinguishing jumps from measurement spikes

**A filter that waits one sample improved the average over a specific mix of faults.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Position RMSE · radians. Echo filter · fault mix 0.094925, Lagged Huber · fault mix 0.144593, Echo filter · clean 0.015339, Kalman smoother · clean 0.014629. Six synthetic fault scenarios · 5 ms reporting lag"></picture>

The filter asks whether the next reading repeats the signed surprise in the current reading. On six recorded pendulum windows with injected faults it reduced mean position RMSE by 34.35% versus a lag-matched Huber filter. The paired row interval was 26.47% to 41.36%. Only the point estimate cleared 30%.

## Limits

Dropping any winning position-step scenario takes the gain below 30%. Spikes alone favored Huber. The rule accepted all 360 equal-pair starts and scored none of 120 velocity onsets. Clean error rose 4.86% versus the lagged Kalman smoother. This tests a scalar ratio only.

The public check recalculates selected comparisons from archived model outputs. It does not rerun the original experiment. The manuscript describes the design and additional diagnostics, including checks that require the original inputs.

## Evidence

[Reported comparison](claim.md) · [Paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [References](references.bib) · [Outside check](outside_check.md) · [Saved scores](scores.json) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and the Python standard library. The script checks selected calculations. Human review and priority remain open.
