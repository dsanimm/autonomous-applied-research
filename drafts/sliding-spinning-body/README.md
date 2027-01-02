# Does a sliding, spinning body always end the same way?

**Open review draft** · AI generated · Unconfirmed and unscored · Priority unresolved

## Final motion of a sliding, spinning body

**Setting.** Rigid body, fixed axisymmetric contact pressure, constant isotropic Coulomb friction, centre of mass on the axis, radius of gyration k, started both sliding and spinning. Tilting and braking-induced pressure changes are ignored. No experiment.

**Claim.** The final sliding-to-spinning ratio is not always unique. With < > the load average over radius r:

1. It is unique for every k if pressure never decreases with radius (plus any rim ring), or is Hertzian.
2. Let ρ* = 2.2230419 (1/ρ* solves an explicit elliptic-integral equation). It is unique for every k and every load whose radii lie within a factor ρ*. For every larger factor, some two-ring load gives two outcomes for some k. So ρ* is sharp. One convexity step is proved by computer interval arithmetic.
3. If 4<r> < <r²><1/r>, bodies with k² between 2<r>/<1/r> and <r²>/2 can end in pure spin or in pure sliding, depending on the start. This needs radii spanning more than ((1+√5)/2)⁴ = 6.854.
4. Pressure falling linearly from a central peak, or as under a rigid cone on an elastic half-space, gives two outcomes for some k.

**Size.** Example: outer radius 1, 20% of load on a ring of radius 0.1, k²=0.5. Starting ratios 0.1 and 0.3 tend to 0.097 and 1.345. The effect can be negligible: the k² window is about 3.6% wide for the elastic cone, 0.5% for rings of ratio 2.3, and under 0.001% for pressure 1−r. Other smoothly decreasing pressures are undecided.

**Closest work.** Goyal, Ruina and Papadopoulos (Wear 143, 1991, part 2, read in part) gave the local stability rule and allowed several final ratios; their axisymmetric examples, ring and uniform disk, have one. Weidman and Malhotra's uniform-pressure disks also have one. I found no uniqueness condition, threshold or axisymmetric two-outcome example. Goyal's 1989 thesis was unavailable and is the main novelty risk.

## Files and open points

[proof](proof.md) · [main check](verify.py) · [separately written check](recheck.py) · [all drafts](../README.md)

Closest earlier work: P. O. and O. B. Fedichev, [mp_arc 09-59](https://web.ma.utexas.edu/mp_arc/a/09-59) (2009), who treat any axisymmetric pressure and report one stable final ratio for four common loads. The proof and checks were read only by sessions of one AI model family.
