[← Applied research](../../README.md) · [Report index](../README.md)

# The cost of separate battery power limits

**Allowing two simultaneous power limits can double the best modeled revenue.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Sharp factor · cyclic operation. θ = 0.25 1.25, θ = 0.50 1.50, θ = 1 2.00, θ = 2 1.50. Separate-limit profit divided by shared-limit profit at attainment"></picture>

A shared limit divides each step between charging and discharging. Separate limits let both use the whole step. For positive capacity and rate limits, 0 < η < 1, free or cyclic terminal charge, and θ = ηC/D, the sharp factor is 1 + min(θ, 1/θ). Constant negative prices attain it with cyclic charge.

## Limits

The model assumes known prices, proportional losses and no self-discharge, wear or switching costs. Within-step switching realizes the shared optimum. Requiring one mode throughout each step changes the problem and removes a size-independent bound. No market return is predicted.

### Separate price replay

The outside reviewer lacked the underlying prices. A later local replay found a **3.876%** maximum on 11 May 2025 among 361 qualifying Germany–Luxembourg days. Modeled values were 748.97 versus 721.02 euros for 1 MW, 2 MWh in grid charge units, efficiency 0.85, empty start, free end and shared value above €20. Days use fixed UTC+1. Annual excesses were 0.644%, 0.217% and 0.032% at one, two and four hours. This exploratory replay has no independent confirmation. The six-zone study was incomplete.

Use [price_replay.py](price_replay.py) with a local 2025 [Energy-Charts](https://api.energy-charts.info/) DE-LU price JSON file as its argument. The archived source credited Bundesnetzagentur / SMARD.de under CC BY 4.0. No prices are bundled.

## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
