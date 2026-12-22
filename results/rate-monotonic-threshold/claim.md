**Setting.** One preemptive processor, rate-monotonic priorities, n periodic tasks released together, deadlines equal to periods T_1<=...<=T_n. Utilizations are uniform on the simplex with total u.

**Claim.** For every n and any periods, let

u* = min_i max_{0<t<=T_i} n·t / sum_{j<=i} T_j·ceil(t/T_j).

This is where n equal utilizations stop being schedulable.

1. The largest schedulable total for a random draw differs from u* by at most 96/√n on average. So u* is the sharp threshold.
2. For 0 < ε < 1/2, schedulability probability falls from 1-ε to ε within a u-interval of length at most 2√((1-ε)/(εn)).
3. The order 1/√n is attained by some periods (even n, half 1, half 3/2). Harmonic periods have zero width.

**Evidence.** Full proof. The exact schedulability limit of 400 small random sets, in rational arithmetic, matched response-time analysis. In simulations (12 period families, n up to 1024) the mean limit was within 0.3/√n of u* and the standard deviation at most 0.15/√n.

**Limits.** The constant 96 is crude: item 1 is uninformative below roughly n = 100,000, where only simulation supports it. u* is computed from the periods and need not converge as n grows. Other deadlines or priority orders are not covered.

**Closest prior work.** Gopalakrishnan (arXiv 0912.3852; Dagstuhl 10071) argued that a sharp threshold exists, asked for its value and conjectured width O(1/√n). Lehoczky, Sha and Ding (1989), whose theorem I know only as restated by Bini and Buttazzo (2005), let the periods be random, uniform on [1,B], and prove a limit that depends on B alone (0.889 for B = 100); the restatement has no formula for given periods. New: arbitrary fixed periods and explicit 1/√n bounds.
