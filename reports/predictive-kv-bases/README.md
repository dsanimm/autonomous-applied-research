[← Applied research](../../README.md) · [Report index](../README.md)

# Choosing a basis for compressed attention

**A blockwise choice of basis reduced perplexity in a simulated two-bit cache.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Test perplexity · lower is better. Full precision 15.98849, Predictive selection 20.80339, Anchor-centered rival 23.33609, Fixed basis, two scales 25.08798. 32 test blocks · extra rivals added at independent review"></picture>

A predictor uses the initial tokens to center keys before rotation. A small codebook then selects a basis per block. On 32 WikiText-2 test blocks with Qwen2.5-0.5B, excess perplexity above full precision fell 34.47% against an anchor-centered rival. Including metadata and protected tokens brings the cost to 2.60547 bits per scalar.

## Limits

The key-only selector ablation also improved on the anchor rival (22.02689). The check uses 512-token contexts and simulated quantization. A block with unusual text exposed tail sensitivity. Neither throughput nor memory use of a fused implementation was measured. The method combines known ingredients.

The public check recalculates selected comparisons from archived model outputs. It does not rerun the original experiment. The manuscript describes the design and additional diagnostics, including checks that require the original inputs.

## Evidence

[Reported comparison](claim.md) · [Paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [References](references.bib) · [Outside check](outside_check.md) · [Saved scores](scores.json) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and the Python standard library. The script checks selected calculations. Human review and priority remain open.
