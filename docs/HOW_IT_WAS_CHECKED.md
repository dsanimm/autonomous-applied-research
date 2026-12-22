[← Back to the front page](../README.md)

# How the results were checked

<picture><source media="(prefers-color-scheme: dark)" srcset="../assets/how-it-was-checked-dark.svg"><img src="../assets/how-it-was-checked-light.svg" alt="Five steps from 130 research runs to 48 confirmed results"></picture>

This page describes the 48 results in the `results` folders of this repository and [its sister repository](https://github.com/dsanimm/autonomous-math-papers).

## The steps

1. **Research run.** One AI agent (mostly Claude Opus) picks or is given a question and searches the literature. It proves or tests a claim, tries to break it, and supplies a script that can be rerun.
2. **Rerun.** A second Opus session reruns the script and reads the proof. This helps, but it is not independent, and it missed several errors that later steps caught.
3. **Blind judging.** GPT-6.3 Astra and Gemini Neon score the claim from 0 to 10 for impact and say whether it looks new and correct. They do not know how it was made and do not see the proof.
4. **Outside check.** A GPT or Gemini model gets the claim and the proof, or the data, and tries to find a fault. Its report is in `outside_check.md` in each folder.
5. **Correction and rescoring.** If the substance changes, both judges score the new text, and those scores replace the old ones.

These steps matter. In the first round, both judges called 16 results new at first. Only 8 of them were confirmed after the full process.

## What the labels mean

| Label | Meaning |
|---|---|
| Confirmed | Both judges said new, neither said incorrect, and the outside check found that the main result holds |
| Impact score | The average of the two judges, from 0 to 10. It is a model's opinion, not a measurement |
| Outside check | The model that tried to find faults in the proof or data |
| Checking script | `verify.py`, run again on 22 December 2026 before publication |

Where a judge wrote "uncertain" on correctness, it was because judges do not see proofs. This applies to seven results. The outside check then covered them.

## What is not included

- Results that failed any step, and results that have not been judged yet.
- Most papers and datasets by other people that were used along the way. Pages say when a script needs one of them. One exception is the US Census Bureau's public national outline, which the map result in the applied repository needs.
- In the outside reports, links and paths to files on our computer were removed or pointed to the published copy. Nothing else was edited, apart from the note at the top.

## Running the scripts

Python 3.11 or later. Most scripts need only NumPy and SciPy:

```bash
pip install numpy scipy sympy mpmath networkx shapely python-flint
cd results/<folder>
python verify.py
```

Most finish within a minute.
