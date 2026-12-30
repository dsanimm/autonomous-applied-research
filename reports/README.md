[← Applied research](../README.md)

# Applied research reports

These reports have cross-family AI scrutiny at the scopes described on each page. They are separate from the original scored collection. No new confirmation labels, impact ratings, journal acceptance or priority claims are implied. Human assessment remains open.

## Analytical results and their limits

For the first two reports, Claude Opus 5.6 reviewed subsequent GPT-6.3 Astra revisions. For the other analytical reports, Astra examined proofs from Claude after blind assessments by both families. Corrections and limits appear beside each argument. Numerical examples help check interpretations and do not certify a proof.

- [**When glacier surface motion reverses sign**](glacier-surface-motion/README.md) — A short ripple in a converging flow can defeat a proposed monotonicity inequality.
- [**How rolling price indices drift**](rolling-geks/README.md) — Different ways to join index windows can accumulate different changes even when prices and quantities repeat.
- [**Which direction is worst for a Gaussian shift?**](gaussian-shift-direction/README.md) — For a circular boundary, moving along the larger spread can give a smaller chance of missing the circle.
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

These studies combine existing methods. They have independent AI reviews of the numerical evidence and overlap with prior work. Their scripts recompute selected comparisons from recorded scores. These incremental results have no novelty rating here. The results are specific to the named datasets, evaluation rules and baselines.

- [**Choosing a basis for compressed attention**](predictive-kv-bases/README.md) — A blockwise choice of basis reduced perplexity in a simulated two-bit cache.
- [**Recovering randomly deleted links**](deleted-links/README.md) — A score built from simulated deletions improved average precision on four networks.
- [**Which cached tokens should survive?**](cache-eviction/README.md) — A product of key and value scores improved two selected single-score baselines.
- [**When neighboring training errors agree**](clustered-training-errors/README.md) — Excluding clusters helped mainly when faults were injected in clusters.
- [**Distinguishing jumps from measurement spikes**](pendulum-filtering/README.md) — A filter that waits one sample improved the average over a specific mix of faults.

## Reproduction

Use Python 3.12 and recent NumPy, SciPy and SymPy for the analytical reports. The benchmark checks need only the standard library. Run each verifier from its own folder with assertions enabled. The manuscript files are uncompiled LaTeX sources. The [file manifest](manifest.json) records the public evidence files and SHA-256 digests for this edition.
