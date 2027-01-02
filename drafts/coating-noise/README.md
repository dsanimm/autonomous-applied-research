# A transmittance limit for two-material coatings at fixed thermal noise

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Claim.** Take coatings of two absorption-free materials with different indices at normal incidence, with noise φ = (total low-index thickness) + γ × (total high-index thickness), thicknesses in vacuum wavelengths. Every layer sequence has transmittance T ≥ sech²(kφ/2 + S). Here k is the decay rate per unit noise of the best periodic two-layer cell (closed equations) and S is an explicit end-layer constant. Infinitely many explicit stacks reach equality in this bound.

**Numbers** (indices 2.10/1.45, silica substrate, light arriving from a medium of index 1, γ = 9.5): k = 0.65972, S = 0.25469. Along the stacks that reach equality, T approaches 2.4035·exp(−0.65972φ) as φ grows; no stack transmits less than the bound.

**Fitted line of Pierro et al. (arXiv:1904.08250).** They conjectured that the quarter-wave formula with γ set to 7.9 bounds all tradeoff curves for T ≤ 0.1 and above the Koppelmann (absorption) limit, about 1e-7. An explicit 12-layer stack (thicknesses in the proof, rounded to four decimals) has T = 0.0672 where the line gives 0.0690, a 2.6% violation. In the lossless model the line is valid but not tight for T up to 0.0309; at 6 ppm it is 0.7% low in noise. Matching the slope exactly needs γ = 7.98344…, and that line is violated by 2.4% at small T.

**Least noise.** At 6 ppm it is 19.5559 (42 layers; a numerical evaluation of a test that excludes every other number of half-turns), only 0.02% below the published numerical 19.560. If γ > (nH/nL)², any stack can be replaced by one no noisier and no more transmitting that is periodic except for its first and last layers.

**Limits.** Only this thickness-weighted noise model. Interference corrections (about 2% in Kondratiev et al., arXiv:1102.3790) exceed the gain over published designs. Absorption and second-wavelength requirements are excluded. Minima are 40-digit evaluations of proved formulas, not interval arithmetic.

**Closest work.** Pierro et al. (2019) computed the fronts, conjectured the line and reported the nearly periodic structure numerically, without proof. Pierro et al. (arXiv:2112.04393) give constructive designs; Kondratiev et al. an approximate analytic optimum; Agrachev–Motta (arXiv:2312.11317) the fastest growth of systems that switch between two matrices. Measuring time in units of noise puts the material costs into those matrices, so the rate k is a problem of a known type and is not claimed as a new kind of result. Their printed formula for this case (4.24) is the quarter-wave value, k = 0.5683 here, which the two-layer cell above exceeds; a further reader should check this comparison. What appears to be new is the end-layer constant with equality at finite noise, the test for the least noise, and the counterexample to the fitted line. The switched-system literature was only sampled.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Related public questions: physics-commons issues 9593, 10253, 14109 and 15350, which have no noise weighting. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
