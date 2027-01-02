# Does a sliding, spinning body always end the same way?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## Final motion of a sliding, spinning body

**Setting.** Rigid body, fixed axisymmetric contact pressure, constant isotropic Coulomb friction, centre of mass on the axis, radius of gyration k, started both sliding and spinning. Tilting and braking-induced pressure changes are ignored. No experiment.

**Claim.** The final sliding-to-spinning ratio is not always unique. Here the final ratio is the limit as the body comes to rest. It can be 0 (the motion tends to pure spin) or infinite (it tends to pure sliding), and "two outcomes" means at least two different limits from different starts. With < > the load average over radius r:

1. It is unique for every k if pressure never decreases with radius (plus any rim ring), or is Hertzian.
2. Let ρ* = 1/u*, where u* is the only solution in (0,1) of an explicit elliptic-integral equation (U(u*) = 1/4 in the proof); ρ* is about 2.22304186. The final ratio is unique for every k and every load whose radii lie within a factor ρ*. For every larger factor, some two-ring load gives two outcomes for some k. So ρ* is sharp. One convexity step is proved by computer interval arithmetic.
3. If 4<r> < <r²><1/r>, bodies with k² between 2<r>/<1/r> and <r²>/2 tend to pure spin from some starts and to pure sliding from others. This needs radii spanning more than ((1+√5)/2)⁴ = 6.854.
4. Pressure falling linearly from a central peak, or as under a rigid cone on an elastic half-space, gives two outcomes for some k.

**Size.** Example: outer radius 1, 20% of the load on a ring of radius 0.1 and 80% on the rim, k²=0.5. Starting ratios 0.1 and 0.3 tend to 0.097 and 1.345. The effect can be negligible. The width of the range of k² with two outcomes, measured as its upper end divided by its lower end minus one, is about 3.6% for the elastic cone, 0.5% for two rings of ratio 2.3 (at the best split, near 60% of the load on the inner ring), and under 0.001% for pressure 1−r. These widths are numerical estimates, not proved bounds. Other smoothly decreasing pressures are undecided.

**Closest work.** Goyal, Ruina and Papadopoulos (Wear 143, 1991, part 2, read in part) gave the local stability rule and allowed several final ratios; their axisymmetric examples, ring and uniform disk, have one. Weidman and Malhotra's uniform-pressure disks also have one. I found no uniqueness condition, threshold or axisymmetric two-outcome example. O. B. and P. O. Fedichev ([Russian Journal of Nonlinear Dynamics 7, 2011](https://nd.ics.org.ru/upload/iblock/14d/ND_2011_v7_n3_10.pdf), in Russian, sections 3, 4 and Fig. 1 read) already state, for any axisymmetric pressure, that the way a body stops is decided by the number and position of the zeros of one function of the ratio, give the stability rule, and say that there is usually one zero besides the trivial one. So the reduction used here is not new; the conditions for one or two outcomes are what appears to be new. Goyal's 1989 thesis was unavailable and is the main novelty risk.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Earlier version of the Fedichev paper: [mp_arc 09-59](https://web.ma.utexas.edu/mp_arc/a/09-59) (2009), who treat any axisymmetric pressure and report one stable final ratio for four common loads. A second AI model family (GPT) checked the proof on 2 January 2027, found that the main result holds, and asked for corrections that have been made. No person has reviewed it.
