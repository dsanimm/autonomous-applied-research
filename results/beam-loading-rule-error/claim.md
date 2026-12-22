**Setting.** An elastic continuous beam (Euler–Bernoulli, constant EI) on unyielding knife-edge supports, no cantilevers, outer ends pinned, fixed or sprung. Downward uniform live load of one intensity may act on any part of any span. Longest/shortest span is at most r ≥ 1.

**Claim.** At any interior support, the true maximum live-load hogging moment is at most F(r) times the value from loading only the two adjacent spans (the arrangement in ACI 318-14 6.4.2(b) and EN 1993-1-1:2005 AB.2):

- F = 1 + r³/(5+6r) for r ≤ 1.5
- F = 1 + r³/(2+4r+2√(6r)) for r ≥ 1.5

This holds for any number of spans; a pinned six-span beam attains it. F is 1.091, 1.241, 1.473 and 2.201 at r = 1, 1.5, 2 and 3, and grows without limit.

Also loading the third span out on each side (the second stays unloaded) cuts the worst excess to r³/(40+48r+24√(10r)) for 10/9 ≤ r ≤ 4.29: 1.6%, 3.3% and 8.6% at r = 1.5, 2 and 3.

**Evidence.** Written proof; exact checks; 60,000 random beams from a separate stiffness solver, none above either bound.

**Limits.** Column stiffness, varying EI, unequal load intensities, settlement, shear deformation and plastic redistribution are excluded. Dead load is covered only where its own support moment is hogging and it has one load factor on all spans. The bound is per support: in a numerical search (5–8 spans, r ≤ 3) the beam's *largest* support moment exceeded the rule's by at most about 11%, so prismatic beams sized by that moment are much less affected.

**Closest work.** Gallet et al. (arXiv 2305.02211; Structures, 2024) sampled random beams and reported errors of 50% and more in steel utilisation for this rule, with permanent load, varying load and varying sections, but no worst-case bound or extremal beam. That loading only adjacent spans is not exact, and that alternate spans beyond them add to it, is textbook knowledge. I found no worst-case factor elsewhere; older textbooks were not searched.
