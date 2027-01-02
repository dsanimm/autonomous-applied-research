# How sharp can a circuit of identical separators be?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## With recycle, the countercurrent value (N+1)/2 is a ceiling only up to four units

**Setting.** N identical two-product units, single feed point, unsplit streams, unit recovery P independent of load. Sharpness S is dR/dP where circuit recovery R = 50%. The middle-fed countercurrent chain (odd N) has S = (N+1)/2.

**Claims.**
1. (N+1)/2 is a ceiling for N ≤ 4: every layout was enumerated and every cut bounded in exact rational arithmetic, giving maxima 1, 1.464, 2 and 2.479. Explicit circuits beat it for every N ≥ 5 (proved). For N = 5 and 6 the maxima 3.023 and 3.802 are numerical estimates from a full enumeration with floating-point roots.
2. Raw S can grow exponentially with N. It has a finite maximum for each N, since there are finitely many layouts, but an explicit family with N = 5r+4, r ≥ 2, has S ≥ 4^r/2 − (2r+3)/4. It cuts at P near 1, its log-odds slope stays below 1 (one unit's value), and its internal flow is huge (4×10^7 at N = 19). So a comparison of circuits that cut at different P depends strongly on the scale used: raw slope and log-odds slope can rank them very differently.
3. The log-odds slope 4P(1−P)S never exceeds N. This bound also follows from a known one (Owen and Horowitz, below). Adding short "exit strings" at both chain ends gives at least N − 2log2(N) − 2.5 for large N, at P = R = 50%: asymptotically twice the chain.
4. That gain costs flow. If T is total unit feed per unit of circuit feed, S ≤ ½√(T/(P(1−P))) at R = 50%. At P = R = 50% the chain meets this exactly, so beating it there needs more flow.

**Size.** Gains start at 0.8% at five units; at seven, one design gives 4.2 against 4.0 for 19% more flow.

**Closest work.** The bound in item 3 follows from the "support bound" of Owen and Horowitz (Nature Communications 14, 1280, 2023): in a continuous-time Markov chain, the log-sensitivity of a ratio of steady-state observables to a parameter is at most the number of states whose exit rates depend on it. Here those are the N units; [proof](proof.md), section 2, gives the translation. What is ours is the circuits that come near the bound with unsplit streams. Item 4 is Wolfowitz's (1947) sequential Cramér–Rao inequality applied to the event "ends in concentrate", with T the expected number of Bernoulli trials; only its use for circuits is ours. Noble (2013, read in part) ranks circuits by slope, evaluated at P = 50%. Exit strings resemble finite-memory coin-testing machines (Hellman–Cover, via a survey). I found no earlier circuit maxima. Meloy 1983 and Wolfowitz: not read.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [exact check of claim 1](certify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Mineral-processing theses and Meloy (1983) were not opened. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
