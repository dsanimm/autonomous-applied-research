[← All results](../../README.md#all-results) · Engineering and imaging

# Lens distortion is a gradient

**The standard camera distortion map is the slope of a single function, which makes undoing it a convex problem.**

| Impact score | Outside check | Checking script |
|---|---|---|
| **4.5 / 10** (GPT-6.3 Astra 5, Gemini Neon 4) | Gemini Neon: the main result holds | Passes, but needs public data not copied here |

<picture><source media="(prefers-color-scheme: dark)" srcset="figure-dark.svg"><img src="figure-light.svg" alt="Where a lens-distortion map stops being reversible. Barrel distortion pulls points inward. Past the turning point, two true positions give the same image position"></picture>

## The question

OpenCV's five-coefficient distortion map is used in most camera calibration. When can it be undone, and how can that be guaranteed?

## The result

The map is the gradient of a scalar function. The largest disc on which it can be inverted then follows from polynomial roots. Inside that disc, undoing the distortion is a convex problem that either finds the unique answer or proves there is none.

The points where OpenCV's own iteration is unstable are characterised, apart from a borderline case.

## Why it matters

Camera software gets a guarantee, and a test for calibrations that cannot be trusted near the image edge.

## Evidence

Full proof. On 28 published calibrations, OpenCV missed by over 0.5 pixel on 9.6% and 0.9% of pixels for two cameras. The convex method recovered all.

## Limits

Plain Newton iteration also worked on every tested pixel that has a true position in the disc, so the gain is a guarantee, not accuracy. Thin-prism and tilted-sensor terms are excluded.

## Files

| File | What it is |
|---|---|
| [claim.md](claim.md) | The exact statement, with all conditions and the closest earlier work |
| [proof.md](proof.md) | The proof |
| [verify.py](verify.py) | The checking script |
| [outside_check.md](outside_check.md) | Report of the outside check |

To run the check: `python verify.py` in this folder. The full run also needs two files of published camera calibrations, `src/dna_rendering.npz` and `src/jrdb.npz`, extracted from the DNA-Rendering and JRDB datasets, which we do not republish. The script passed on 22 December 2026 with that data in place.

> No human expert has reviewed this result yet. [How it was checked](../../docs/HOW_IT_WAS_CHECKED.md)

---

← [Planning transit lines on tree networks](../transit-line-planning-on-trees/README.md) · [Reconfiguring power feeders](../power-feeder-reconfiguration/README.md) →
