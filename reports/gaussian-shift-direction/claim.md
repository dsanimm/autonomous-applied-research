# When is the major axis the worst shift direction in the ARAIM horizontal reference bound?

Racelis and Joerger (NAVIGATION 73(1), 2026, Sec. 2.3) conjecture, without proof, that for r ~ N(0,P) in the plane and a shift of fixed length T, P(‖r+Tu‖ > l) is largest when u is the major axis of P. Take axis standard deviations a≥b>0 and l,T>0. At T=0 all directions tie.

**False in general.** For a=1, b=0.2, T=1, l=1.2 the risk is 0.442 along the major axis and 0.579 along the minor. For b<a and T ≥ l the major axis is always the least risky direction.

**Proved when l² ≥ T² + 4a².** The constant 4 cannot be lowered for all shapes together. The condition holds automatically if the major-axis risk is at most 2Q(2) = 4.55% (where Q is the standard normal upper tail). At a solution of the nonnegative risk sum, each included mode with weight P(H_i)≥22 P_Alloc has major-axis conditional risk ≤1/22<2Q(2). For that term the major-axis substitution is valid under the stated Gaussian and independence assumptions. This does not validate the full equation for other modes. At allocation 10⁻⁷, weights 10⁻⁵ and 10⁻⁴ pass and 10⁻⁸ fails this sufficient test. Check the actual hypothesis weights and error model before drawing operational conclusions.

There is no uniform direction guarantee here in the intermediate region. No bound on operational integrity follows.

**Closest work.** Racelis and Joerger state the conjecture. Mathew and Nordström (1997, only abstract fragments read) order probabilities of a rotated centred ellipse by noncentrality; here Euclidean shift length is fixed. Limited searches found no earlier proof.

Assumes exactly Gaussian errors and a shift independent of r. No satellite geometry was simulated.
