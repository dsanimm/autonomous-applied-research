# Flattest map of the contiguous United States (1:5,000,000 Census outline)

**Setting.** The Earth is a sphere. The region is the 48 contiguous states and DC as drawn in the Census Bureau's 1:5,000,000 national outline (2023); the mainland is its largest connected piece. A map is continuous, locally one-to-one and locally bi-Lipschitz; it may overlap itself. Its scale ratio is M/m for the best constants with m·length(path) ≤ length(image) ≤ M·length(path) for every rectifiable path. For smooth maps this is largest over smallest local scale, over all points and directions.

**Claim.** The infimum of the scale ratio over all maps of this region lies between 1.0060 and 1.00715.

- *Upper side.* A piecewise map, tabulated with 3,660 vertices and 6,656 triangles, has ratio at most 1.00715 and does not overlap itself. It covers the whole region.
- *Closed form.* A degree-7 polynomial with 35 complex coefficients has ratio below 1.010 on the same region, also without overlap.
- *Lower side.* Every map of the mainland alone already has ratio above 1.0060, even if it overlaps itself. Maps that cut the mainland into separate pieces are not covered.

The proof is computer-assisted, using double precision with explicit slack. The exact infimum, and whether forbidding overlap changes it, are not determined here.

**Comparison.** On the same outline Albers (29.5°, 45.5°) gives 1.0288 and Lambert conformal conic (33°, 45°) 1.0311. The best conformal map gives about 1.0114 on the covering polygon (numerical estimate, not certified).

**Limits.** Finer coastlines (1:500,000) reach slightly outside the tabulated piecewise map, which would have to be refitted for them.

**Closest prior work.** Petrunin (arXiv 2608.20265, 2026) says an exercise, solution unpublished, yields a US map of about 1.01, possibly overlapping, and expects better; the paper has no explicit map or US lower bound. Milnor's 1969 disk theorem, applied to the largest disk inside the mainland (radius about 1,036 km), already gives a lower bound of 1.0044. Tobler tabulated empirical US maps, and Snyder (1994) optimised US maps within restricted families, with larger scale ranges. General minimum-distortion mesh algorithms exist (Garanzha et al., 2024); we found no US value but could not open that paper's full text.
