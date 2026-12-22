# A proved upper bound on mean waiting time in GI/GI/1

**Setting.** Any stable FCFS queue with i.i.d. interarrival times, independent i.i.d. service times and finite variances. Load is ρ<1, squared coefficients of variation are c_a² and c_s², time unit is the mean interarrival time.

**Proved.**
1. For all ρ in (0,1):
 E[W] ≤ [(1 − 2(1−ln 2)(1−ρ))·c_a² + ρ²c_s²] / (2(1−ρ)), where 2(1−ln 2) ≈ 0.614. No constant above 2/3 can replace it.
2. A sharper bound from one scalar equation (proof.md, Theorem 1) is strictly below Daley's 1977 two-moment bound (his equation 1.5) whenever c_a²>0.
3. Chen and Whitt (2020, Remark 3.3) wrote of their formula (3.4): "We conjecture that formula (3.4) is a legitimate overall UB." This holds for ρ ≥ 1/2 and c_a² ≤ 2; the conjecture over all loads and variances stays open. Daley, Kreinin and Trengove (1992, Conjecture III) had already proposed the same coefficient.

**Closest work.** Daley's bound has (1−ρ)² where item 1 has 0.614(1−ρ); item 1 is smaller when ρ > 0.387. Van Leeuwaarden (arXiv 2612.14595, December 2026) disproved the conjectured worst case; the sharp bound remains open.

**Numbers.** For c_a²=c_s²=4, ρ=0.9: Daley 36.00, item 1 34.97, item 2 34.82; a known two-point example approaches 34.72.

**Checks.** Proved by hand, except item 3 also uses a 695-box exact rational cover. None of 300 pre-registered random queues violated items 1 or 2.

**What changes.** Users of a guaranteed two-moment bound can replace Daley's with a smaller one; the leading heavy-traffic term is unchanged.

**Limits.** Correlated interarrival times are not covered. Bounds that use more than the four separate moments, such as Daley's equation 1.6 (moments of the positive part of interarrival minus service time) or Calo and Schwartz (1977), can be smaller. That no constant above 2/3 works was essentially visible in the 1992 survey's limiting example.
