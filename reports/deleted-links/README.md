[← Applied research](../../README.md) · [Report index](../README.md)

# Recovering randomly deleted links

**A score built from simulated deletions improved average precision on four networks.**

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Macro average precision · higher is better. Joint deletion score 0.196954, Scalar variant 0.186670, Best external comparator 0.163020. Four networks weighted equally · random deletion"></picture>

An observed link changes the paths that could predict it. The method calculates the features left behind if the link disappears, then compares similar candidates. On ten splits per network, it ranked missing links earlier than the frozen external comparators on average. A simpler internal score had slightly better ROC AUC.

## Limits

The first development criterion failed. The locked comparison used a revised criterion. A later test failed its retrieval target and lacked a matched tree ablation. The path correction specializes an existing recurrence. No general advantage over strong learned predictors follows.

The public check recalculates selected comparisons from archived model outputs. It does not rerun the original experiment. The manuscript describes the design and additional diagnostics, including checks that require the original inputs.

## Evidence

[Reported comparison](claim.md) · [Paper (PDF)](paper.pdf) · [LaTeX source](paper.tex) · [References](references.bib) · [Outside check](outside_check.md) · [Saved scores](scores.json) · [Verifier](verify.py)

From this folder run `python -X utf8 -B verify.py` with Python 3.12 and the Python standard library. The script checks selected calculations. Human review and priority remain open.
