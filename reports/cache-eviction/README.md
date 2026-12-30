[← Applied research](../../README.md) · [Report index](../README.md)

# Which cached tokens should survive?

**A product of key and value scores improved two selected single-score baselines.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Test perplexity · lower is better. Full cache 14.37593, Age-normalized attention 15.34461, GeoProd 15.85509, Raw-norm product 15.89341. 32 blocks · attention reference uses extra information"></picture>

GeoProd ranks tokens by angular distance from a key anchor times distance from the value mean. At a logical limit of 204 active slots per head on Qwen2.5-0.5B it retained 35 of 64 passkey prefixes. A raw-norm product came close and an attention-based score had lower perplexity but no prefix hits.

## Limits

Centering remains inconclusive. Stricter answer matching cut independent prefix hits from 23 to 19 of 32. The original code kept two keys. A one-key check at matched batch size does not establish fused-kernel speed or physical memory savings.

The public check recalculates selected comparisons from archived model outputs. It does not rerun the original experiment. The manuscript describes the design and additional diagnostics, including checks that require the original inputs.

## Evidence

[Reported comparison](claim.md) · [Paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [References](references.bib) · [Outside check](outside_check.md) · [Saved scores](scores.json) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and the Python standard library. The script checks selected calculations. Human review and priority remain open.
