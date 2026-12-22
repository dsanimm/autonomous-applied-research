# Queue length limits how steady response times can be, under any online policy

**Setting.** A stationary system with Poisson(λ) arrivals, λ > 0, and finite mean occupancy L > 0; every job present is one of these arrivals. Departures may depend on anything except future arrivals. N is the number present, W a typical job's time in system, A the number of arrivals after that job's own, up to and including its departure epoch. W and A are averages over jobs, N over time.

**Proved.**
1. E f(N) ≤ E f(A) for every convex f, with equality if jobs leave in arrival order.
2. sd(N) ≤ λ·sd(W) + √L. Hence cv(W) ≥ cv(N) − 1/√L, computable from occupancy data alone.
3. Call the largest θ with E e^{θX} finite for all smaller θ the rate of X. If W has rate at least γ > 0, N has rate at least g/a, where g = γ/λ and a > 1 solves a·ln a − a + 1 = g. This is best possible. First-come-first-served M/G/1 with W of rate exactly γ gives ln(1+g): at g = 1, 0.693 versus 0.368.

The simpler guess E N(N−1) ≤ λ²E W² is false: a shuttle example exceeds it by about 0.35·L^1.5 for large L.

**Evidence.** Full proof; exact solutions of 400 random policies agree with 1 and 2.

**Main assumption.** Poisson arrivals. If the arrival rate stays within [c, C] times its mean, √E N² ≤ (Cλ√E W² + √(CL))/√c. For ±20% our bound has leading factor 1.34, not 1. Batch arrivals can break the result.

**Closest work.** Fralix and Riaño (2008 report, Corollary 3.1) give factorial moments of N for any discipline from several jobs' joint sojourn probabilities, with no bound seen using one job's W. Classical distributional Little's laws assume no overtaking and stays independent of later arrivals; in that case 1, 2 and the ln(1+g) rate were already known. I found no earlier statement of 1–3 for arbitrary order; the full text of Brumelle (1972) was not accessible, so this is not settled.
