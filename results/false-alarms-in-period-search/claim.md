**Claim.** Baluev's closed false-alarm formula for the Lomb-Scargle periodogram (Astropy `baluev`, `davies`) is not an upper bound for all observing times when frequencies are searched finely, however large the frequency limit relative to the inverse time span T.

**Proof (white Gaussian noise of known variance, equal weights, floating mean, continuous search).** For any limit m/T, m > 1, and threshold z > 0, place N−1 times in a sufficiently short run and one far away. For large enough N (order m² suffices), the true false-alarm probability exceeds the formula, by a factor whose limit is at least 2.19 at z = 8.

**Simulation.** 99 times within 30 days plus one ten years after the start, searched to 1.1/T with Astropy's default normalisation: on a fine frequency grid the rate is 0.00130 ± 0.00001 where the formula says 0.001. Astropy's default grid has only six frequencies here, misses the narrow feature and gives 0.0005, so there the formula is safe.

**Real HARPS times (equal weights, simulated noise, level 0.001).** The probability was flagged too small in only 2 of 300 sampled targets at 10/T and 4 of 300 at 1.5/T; four of these six were clearly reconfirmed, the worst at 1.42 ± 0.05 times nominal. For most targets the formula was conservative. Of five listed predictions, four failed wholly or partly.

**Closest work.** Baluev (2008) concludes numerically that aliasing errors do "not favour false alarms". Baluev (2013), for one strongly aliased design, finds such formulas "still work as an upper limit". Others warn of inaccuracy under aliasing. In a limited search we found no earlier counterexample.
