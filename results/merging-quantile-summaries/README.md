[← All results](../../README.md#all-results) · Data systems and networks

# Merging quantile summaries

**Greenwald–Khanna quantile summaries cannot always be merged compactly, but another deterministic summary can.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **6.0 / 10** (GPT-6.3 Astra 6, Gemini Neon 6) | GPT-6.2 Sol: the main result holds | Passes with the files in this folder |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Merged GK summaries can be forced to grow like the square root of the data. Items that any deterministic merge must keep at 1% error, against the published limit for one GK summary built from a single stream"></picture>

## The question

Databases estimate medians and percentiles from small summaries of huge data. The 2012 paper "Mergeable Summaries" (Agarwal and co-authors) could not settle whether the widely used Greenwald–Khanna (GK) summary can be merged freely. It conjectured that it cannot, and that any deterministic mergeable summary must grow in line with the data.

## The result

1. **The first conjecture is true.** For error ε = 1/(2k) with k ≥ 2, and n = M(M+1)/ε items, there are M GK summaries, each compressed after its last item, that no deterministic comparison-based procedure can merge into an ε-summary with fewer than (k−1)·M items. For fixed ε this grows like √n. With compression only when the next item arrives, as first published, the same size is forced at a slightly larger n.
2. **The second conjecture is false.** A deterministic summary of size O(ε⁻¹ log³ εn) merges in any order, without knowing n in advance.

## Why it matters

Designers of distributed quantile code cannot rely on compact GK merges at a fixed error. They need tighter inputs or another summary.

## Evidence

Full proofs of both parts, plus exact checks that run the published GK algorithm.

## Limits

Part 1 needs the same ε before and after merging. If the output may have error 1.1ε, the bound stays below 10(k−1). Part 2 uses a standard argument, and a version with a known limit on n was already published.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |
| [compactor.py](compactor.py), [gk01.py](gk01.py), [heldout.jsonl](heldout.jsonl), [spark_port.py](spark_port.py) | Helper scripts and stored numbers used by the check |

To run the check: `python verify.py` in this folder. It passed on 22 December 2026 on exactly these files.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

[Newest-first merging in log-structured databases](../newest-first-lsm-merging/README.md) →
