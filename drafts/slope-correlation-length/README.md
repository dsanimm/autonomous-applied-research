# When does assuming uniform soil strength underestimate the probability of failure?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

[PDF](paper.pdf) · [LaTeX source](paper.tex) · [check](verify.py) · [all drafts](../README.md)

Soil strength varies from place to place. A quick reliability calculation ignores this and treats the strength as random but the same everywhere. Finite-element studies had shown that this is sometimes the unsafe choice, mostly when the safety factor is low or the strength is very variable. This note gives a formula for when that happens, in a simplified model where the soil fails along the weakest of a family of slip paths.

- **Main result.** If strength changes slowly and smoothly with distance and one slip path is critical, the quick calculation is unsafe when ln F < ln(1+V²)(R − ½) (lognormal strength, F = mean safety factor, V = coefficient of variation). R depends only on geometry. It is about 1.6 for circles through the toe of an undrained slope, so the switch is at F = 1.27 for V = 0.5.
- **The formula is not the whole story.** It is for long correlation lengths. If it fails, the quick calculation can still be unsafe at shorter lengths, above all when a second slip path has nearly the same safety factor. With an exact tie between paths whose centres differ, it is always unsafe at some length.
- **Size.** 60° clay slope, F = 1.5. With a firm layer at the toe no unsafe case was found in simulation for V up to 0.5. With clay continuing one slope height below the toe and V = 0.5, the failure probability was up to about 9% higher than the quick value (about 12% with exponential correlation).
- **Check against published work.** Critical V from slip circles is 0.08 to 0.18 higher than finite-element values we read off graphs in Griffiths, Huang and Fenton (2009), with the same trends. Circles therefore understate the effect; a real slope can be affected at a lower V than this model says.

**Not new:** the question, the finite-element thresholds and the explanation (averaging against choice of path). **Not checked:** the full texts of the papers by Ching and co-workers, which may contain a related condition. One step of the parallel-line theorem is a numerical check in ordinary double precision. Friction, random load and site data are not covered.

Files: `paper.tex`; `verify.py` (about 15 seconds; `--plant` inserts an error in the main formula and must fail); `slope_runs/` (the longer slope simulations behind Table 2, with their outputs; its exponential-correlation results use too few points per circle and are superseded); `referee_check.py` (independent check, and the source of Table 3: parts C and D).
