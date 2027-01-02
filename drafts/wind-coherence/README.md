# The Frøya (NPD) coherence formula is not a valid coherence

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Offshore design documents give a formula for how strongly wind gusts at two points are linked. Simulation programs such as TurbSim use it to build a matrix at every frequency. For real wind that matrix can never have a negative eigenvalue.

**What is shown.** With this formula negative eigenvalues occur for some finite set of points near any chosen point above the sea, at every positive frequency and wind speed, and no choice of phase avoids this. (The wind spectra at the points must be positive.) The cause is the exponent 1.25 for vertical distance next to the exponent 1 for lateral distance under a square root. The factor for height is a second defect, at low frequency. On the two user grids recomputed here the matrices have negative eigenvalues far larger than rounding errors, which is enough to make a Cholesky factorization fail. This does not establish what stopped the original runs. Small or coarse grids can still work. The numbers take the formula as the coherence itself, as TurbSim does, and not as its square.

**What to do.** If the matrix has negative eigenvalues, set them to zero and rescale the diagonal to 1. The result is singular, so an ordinary Cholesky routine can still stop on it. Use the factor that the eigenvalues and eigenvectors give directly (the paper has the steps). On five grids this changed the variance of the rotor-averaged wind by about 0.01 %. Do not use the workaround posted in OpenFAST issue 386, which freezes the coherence below the first usable frequency: on those grids it cut that variance (up to 0.1 Hz) by 40 to 70 %. The paper also gives a formula valid for all points, but it changes the coherence more than clipping does.

**Weak points.** The exponent theorem uses standard ideas and may already be known; Zastavnyi (2000) could not be opened. API RP 2MET itself was not read: the formula comes from a classification guide and the TurbSim source. TurbSim was not run, no turbine loads were computed, and the failing order quoted in the issue (21) was not reproduced (46 here).

**Review.** A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.

**Files.** `paper.tex`. `verify.py` checks the main numbers in about a minute and exits with 1 on failure; `python -B verify.py --plant` changes 1.25 to 1, and the run then fails as it should. `table.py` recomputes Table 1 (several minutes; needs `kern.py`), with output in `table.log`.
