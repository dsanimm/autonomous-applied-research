[← Applied research](../README.md)

# Applied research reports

This index contains [17 analytical reports](#analytical-results-and-their-limits), [five benchmark studies](#earlier-benchmark-studies) and [eight numerical examples](#numerical-examples). All are separate from the original scored collection. The analytical reports and benchmark studies received cross-family AI review within the limits described on each page. Human review and priority remain open.

## Analytical results and their limits

Claude Opus 5.6 reviewed GPT-6.3 Astra revisions of the glacier and rolling price index reports. For the pricing and storage reports, Gemini Helium and Gemini Neon respectively produced the original arguments. Astra and Opus 5.6 assessed those claims blind. A separate Astra referee examined the original models and identified corrections incorporated in the published proofs. The impact scores on those pages apply to the earlier claims. For the earthquake report, Codex Sol independently derived the idealized result from a broader Claude Opus study that failed its evaluation. Astra checked the revised exposition. The original evaluation stands. Claude Opus 5.6 separately reviewed the robust panel and moment truncation arguments. Both reports are provisional and unscored. The moment report identifies a center-column comparison added after review. For the remaining analytical reports, Astra examined proofs from Claude after blind assessments by both families. Numerical checks cover selected calculations. Each proof states the full argument.

- [**When glacier surface motion reverses sign**](glacier-surface-motion/README.md) · [PDF](glacier-surface-motion/paper.pdf) · [Source](glacier-surface-motion/paper.tex) — A short ripple in a converging flow can defeat a proposed monotonicity inequality.
- [**How rolling price indices drift**](rolling-geks/README.md) · [PDF](rolling-geks/paper.pdf) · [Source](rolling-geks/paper.tex) — Different ways to join index windows can accumulate different changes even when prices and quantities repeat.
- [**When twice as many differences give a less precise estimate**](shared-earthquake-pairs/README.md) — In a model of independent exponential earthquake magnitudes, pairs that share an endpoint can raise the limiting variance by 50% despite doubling the limiting pair count per event.
- [**How much can joint design save on repeated experiments?**](robust-panels/README.md) — With exact neighbor responses on a causal tree, the width of each panel limits how much a joint design can save over repetition.
- [**What does it cost to preserve moments when truncating a Markov chain’s step count?**](moment-truncation/README.md) — An endpoint construction gives the worst-case error across chains. A separate bound applies to grids with a specified 11-row band.
- [**Which direction is worst for a Gaussian shift?**](gaussian-shift-direction/README.md) — For a circular boundary, moving along the larger spread can give a smaller chance of missing the circle.
- [**The cost of having two products**](two-item-static-pricing/README.md) — At every supply of at least two copies per product, the worst-case welfare guarantee for fixed prices is strictly lower with two products than with one.
- [**How much can a profit-seeking battery save?**](strategic-storage/README.md) — With two demand levels and cubic prices, the battery retains at least 175/256 of the planner’s possible cost savings. The fraction is sharp.
- [**The cost of separate battery power limits**](battery-power-limits/README.md) — Allowing two simultaneous power limits can double the best modeled revenue.
- [**Positive correlation in Brewer sampling**](brewer-sampling/README.md) — Even with exactly three places, choosing one unit can make another more likely.
- [**Two fire temperatures for one pixel**](fire-temperature/README.md) — Two infrared bands can match either a tiny hot patch or a much larger cool patch.
- [**When two channels identify soil moisture**](soil-moisture/README.md) — A bound on canopy transmission rules out a second exact moisture solution.
- [**How far the surface current can turn**](ekman-angle/README.md) — Two layers reach the extreme angles allowed by monotone mixing at fixed contrast.
- [**When doubling test items still fails**](test-item-twins/README.md) — Repeating selected questions can leave two error rates impossible to distinguish.
- [**When resetting stakes less often helps**](resetting-stakes/README.md) — The answer depends on whether winnings ride, the allowable positions and risk aversion.
- [**How many assets get positive weight?**](minimum-variance-holdings/README.md) — The shape of the factor exposures controls how quickly the number held grows.
- [**A stability bound for rotating cylinders**](odd-viscosity/README.md) — Odd viscosity must clear a calculable threshold to destabilize axisymmetric flow.

## Earlier benchmark studies

These studies combine existing methods. They have independent AI reviews of the numerical evidence and overlap with prior work. Their scripts recompute selected comparisons from recorded scores. These checks produce no new measurements. These incremental results have no novelty rating here. The results are specific to the named datasets, evaluation rules and baselines.

- [**Choosing a basis for compressed attention**](predictive-kv-bases/README.md) · [PDF](predictive-kv-bases/paper.pdf) · [Source](predictive-kv-bases/paper.tex) — A blockwise choice of basis reduced perplexity in a simulated two-bit cache.
- [**Recovering randomly deleted links**](deleted-links/README.md) · [PDF](deleted-links/paper.pdf) · [Source](deleted-links/paper.tex) — A score built from simulated deletions improved average precision on four networks.
- [**Which cached tokens should survive?**](cache-eviction/README.md) · [PDF](cache-eviction/paper.pdf) · [Source](cache-eviction/paper.tex) — A product of key and value scores improved two selected single-score baselines.
- [**When neighboring training errors agree**](clustered-training-errors/README.md) · [PDF](clustered-training-errors/paper.pdf) · [Source](clustered-training-errors/paper.tex) — Excluding clusters helped mainly when faults were injected in clusters.
- [**Distinguishing jumps from measurement spikes**](pendulum-filtering/README.md) · [PDF](pendulum-filtering/paper.pdf) · [Source](pendulum-filtering/paper.tex) — A filter that waits one sample improved the average over a specific mix of faults.

## Numerical examples

[**When a change of units changes the answer**](numerical-sensitivity/README.md) walks through six changes of scale or offset and two boundary cases on specified software builds. These are worked examples, including documented behavior. They carry no novelty or confirmation rating.

## Reproduction

Use Python 3.12 and the dependencies on each page. The pricing verifier uses python-flint 0.9.0. The storage verifier uses SymPy 1.14.0 and mpmath 1.3.0. The benchmark checks need only the standard library. The numerical examples list the exact builds used. Run each verifier from its own folder with assertions enabled.

The seven linked PDFs were built from the accompanying LaTeX sources using Tectonic 0.17.0 with `SOURCE_DATE_EPOCH=1798606285`. The [file manifest](manifest.json) records the public evidence files and SHA-256 digests for this edition.
