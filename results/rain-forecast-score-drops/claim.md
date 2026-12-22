**Claim.** The Fractions Skill Score (FSS), which judges rain forecasts by neighbourhood width, can fall by up to 1/2, and never more, from one odd width to the next.

**Proved.** The bound holds for square windows on periodic grids, or when rain lies clear of the domain edge. Widths 1 to 3 come arbitrarily close to 1/2, even with equal rain areas. From width n≥7 to n+2 the fall is at most 8/(n+6). If windows are centred only inside the domain and rain touches its edge, the largest 1-to-3 fall for yes/no rain fields lies between 0.572 and 7/11.

So an equal-area forecast can pass the usual fixed threshold (0.5 + half the observed rain frequency), fail at a larger width, then pass again. On a 5×5 domain with zeros outside and three rain cells per field, FSS is 0.667, 0.516, 0.893 against 0.56. No smaller square domain allows this with equal cell counts (exhaustive search).

**Real rain.** US forecasts of one-hour rain, six hours ahead, 48 start times in 2024: no pass-then-fail in 1,031 equal-frequency comparisons (largest fall 0.008); 7 in 725 with fixed cut-offs. Comparisons overlap.

**Prior work.** That FSS need not rise with width is known: Crawford et al. (2022) say so, for forecasts with unequal rain areas. Antonio and Aitchison (2025) show a forecast that passes, fails and passes again against their own width-dependent reference level. New here are the exact limit on the fall and the smallest example at the usual fixed threshold. We found neither in a limited search.
