# Outside check

GPT-6.3 Astra examined a Claude research result after blind assessment by Astra and Claude Opus 5.6. The referee retained the main argument subject to corrections. These excerpts cover the original submission, including some diagnostics omitted from this edition. The narrower [statement](claim.md) and [proof](proof.md) incorporate corrections. No human review or priority finding.

## Reasoning

The analytic lower bound and limiting sharpness hold. For nonzero axial wavenumber the weighted energy identity cancels cF=G. Writing v=rq makes the cross derivative a boundary term since r³c′ is constant. Young's inequality yields c−β²(1−c)²/4, minimized in the threshold sense at the inner wall for either speed ordering. At equality the radial derivative still forces v=0, then Mu=0. At zero wavenumber continuity and no slip force u=0, leaving viscous decay of the other components. In the limiting plane problem the high-wavenumber test at G=|β|a²(1+α)/(2α) gives limiting form 1−β²(1−α)²/(4α). Coercivity, compactness, continuity and a change of sign of the minimum give a real growing eigenvalue. The nonlinear cancellation works for smooth periodic axisymmetric solutions. My independent integrated-Legendre Galerkin calculation reproduced the coarse 2R grid values 362.593 and 139.112, but refining wavenumber gives stationary crossings 348.395 and 138.726. At η=.5, k=6.3622 and speed 350, growth was +.08659 at orders 72,96,128. At 1.01R both reported speeds gave positive growth at orders 96 and 128 (k≈3338.46 and 385.53). Replaying the supplied 3D Galerkin discretization in batches gave no growth in A (900 draws × 6 speeds, maximum −9.94) or B (500 × 6, maximum −10.08). C gave 6/10 detected onsets, m=0 first each time. These are sampled results.

## Prior work checked

[Du and Podgornik](https://arxiv.org/pdf/2309.09594) give the underlying equations, inviscid criterion and curves. [Later shear-flow work](https://arxiv.org/pdf/2609.01566) addresses viscosity ratios in planar shear, without this rotating annulus theorem. [Roberts' classical setting](https://pages.uoregon.edu/rjd/pub1961-1970.htm) supplies ordinary-viscosity onset benchmarks. [Ferraro](https://arxiv.org/pdf/astro-ph/0703294) and [Quataert et al.](https://arxiv.org/pdf/1412.1097) discuss gyroviscosity and the role of parallel viscosity, not this isotropic dissipation threshold. No earlier direct implication located.

## Limits of the check

Roberts' original 1965 appendix and Synge full text unavailable. Checked bibliographic and citing material. No independent proof of finite-gap sharpness or nonaxisymmetric stability. Numerical scans cannot exclude missed modes. File contents alone cannot establish when predictions were made.
