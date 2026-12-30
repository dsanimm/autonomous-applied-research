[← Applied research](../../README.md) · [Report index](../README.md)

# How rolling price indices drift

**Different ways to join index windows can accumulate different changes even when prices and quantities repeat.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Fresh scanner test · 13 months. P1 · within-group spread 15, P2 · direction of gap 12, P3 · closeness of pair 12. Categories passing out of 18 · at least 14 required for each"></picture>

For a reversible bilateral index, adding one month cancels all shared links. The two boundary terms determine cycle drift. Movement and recalculated window splices agree over full cycles. A two-product example makes every fixed mixture of lags unbounded for a suitable cycle. Published averages require the precise averaging rules in the proof.

## Limits

The first eight-category scanner test was incomplete. In 18 further eligible categories two predictions passed and two failed. At 13 and 25 months the seven-method median annual spreads were 0.540 and 0.647 log points. Movement versus recalculated mean gave 0.105 and 0.110, with both intervals crossing the assumed 0.10 margin. One retailer cannot establish bias, headline inflation effects or cumulative drift in stores.

The [prespecified design](protocol.md) used one historical retailer. The 25-month median end-level gap was smaller, yet annual seven-way sensitivity often rose. Neither spread estimates bias. Continuous-item results also failed the direction and gap predictions.

The offline check reconstructs the cyclic bounds and resamples [category summaries](practice.json). No scanner records are redistributed. With authorized [Dominick’s movement archives from the Kilts Center](https://www.chicagobooth.edu/research/kilts/research-data/dominicks), place the 19 named ZIPs in a separate folder. Run `python -B fresh.py FOLDER` and then `python -B verify.py --panels FOLDER` to check all 19 category records, including excluded shampoo. The earlier eight are included only as summaries.

## Evidence

[Exact statement](claim.md) · [Proof](proof.md) · [Outside check](outside_check.md) · [Verifier](verify.py) · [Paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [Prior work](prior.md)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and NumPy and SciPy. The script checks selected calculations. Human review and priority remain open.
