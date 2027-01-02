# A transmittance limit for two-material coatings at fixed thermal noise

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

**Claim.** Take coatings of two absorption-free materials with different indices at normal incidence, with noise φ = (total low-index thickness) + γ × (total high-index thickness), thicknesses in vacuum wavelengths. Every layer sequence has transmittance T ≥ sech²(kφ/2 + S). Here k is the decay rate per unit noise of the best periodic two-layer cell (closed equations) and S is an explicit end-layer constant. Infinitely many explicit stacks reach equality.

**Numbers** (indices 2.10/1.45, silica substrate, γ = 9.5): k = 0.65972, S = 0.25469, so T ≈ 2.4035·exp(−0.65972φ) at small T.

**Fitted line of Pierro et al. (arXiv:1904.08250).** They conjectured that the quarter-wave formula with γ set to 7.9 bounds all tradeoff curves for T ≤ 0.1 and above the Koppelmann (absorption) limit, about 1e-7. An explicit 12-layer stack has T = 0.0672 where the line gives 0.0690, a 2.6% violation. In the lossless model the line is valid but not tight below T = 0.031; at 6 ppm it is 0.7% low in noise. Matching the slope needs 7.983, and that line is violated by 2.4% at small T.

**Least noise.** At 6 ppm it is 19.5559 (42 layers), only 0.02% below the published numerical 19.560. If γ > (nH/nL)², any stack can be replaced by one no noisier and no more transmitting that is periodic except for its first and last layers.

**Limits.** Only this thickness-weighted noise model. Interference corrections (about 2% in Kondratiev et al., arXiv:1102.3790) exceed the gain over published designs. Absorption and second-wavelength requirements are excluded. Minima are 40-digit evaluations of proved formulas, not interval arithmetic.

**Closest work.** Pierro et al. (2019) computed the fronts, conjectured the line and reported the nearly periodic structure numerically, without proof. Pierro et al. (arXiv:2112.04393) give constructive designs; Kondratiev et al. an approximate analytic optimum; Agrachev–Motta (arXiv:2312.11317) growth rates of two-matrix switched systems per unit time, without material costs, end terms or optics. That last literature was only sampled.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Related public questions: physics-commons issues 9593, 10253, 14109 and 15350, which have no noise weighting. The proof and checks were read only by sessions of one AI model family.
