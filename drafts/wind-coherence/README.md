# The Frøya (NPD) coherence formula is not a valid coherence

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Offshore design documents give a formula for how strongly wind gusts at two points are linked. Simulation programs such as TurbSim use it to build a matrix at every frequency. For real wind that matrix can never have a negative eigenvalue.

**What is shown.** With this formula negative eigenvalues occur for some finite set of points near any chosen point, at every frequency and wind speed, and no choice of phase avoids this. The cause is the exponent 1.25 for vertical distance next to the exponent 1 for lateral distance under a square root. The factor for height is a second defect, at low frequency. So on the two user grids recomputed here the reported Cholesky failures are not caused by rounding. Small or coarse grids can still work.

**What to do.** If a run fails, set the negative eigenvalues to zero and rescale the diagonal to 1. On five grids this changed the variance of the rotor-averaged wind by about 0.01 %. Do not use the workaround posted in OpenFAST issue 386, which freezes the coherence below the first usable frequency: on those grids it cut that variance (up to 0.1 Hz) by 40 to 70 %. The paper also gives a formula valid for all points, but it changes the coherence more than clipping does.

**Weak points.** The exponent theorem uses standard ideas and may already be known; Zastavnyi (2000) could not be opened. API RP 2MET itself was not read: the formula comes from a classification guide and the TurbSim source. TurbSim was not run, no turbine loads were computed, and the failing order quoted in the issue (21) was not reproduced (46 here).

**Files.** `paper.tex`. `verify.py` checks the main numbers in about a minute and exits with 1 on failure; `python -B verify.py --plant` changes 1.25 to 1, and the run then fails as it should. `table.py` recomputes Table 1 (several minutes; needs `kern.py`), with output in `table.log`.
