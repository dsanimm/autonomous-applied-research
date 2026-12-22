**Claim.** A shared budget is divided among d options. Voters have arbitrary non-negative linear utilities, not all zero for any voter. Poll n random voters and maximize the sum of log utilities plus λ·Σ log(share).

For the whole population:

1. For any alternative division fixed beforehand, the expected ratio (its utility / ours) is at most (1+√((d−1)/(n+1)))² with λ=√((n+1)/(d−1)), and at most 1+d(d+2)/(n+1) with λ=d+2.
2. For n≥3 and another explicit λ, with probability 1−δ, no group of any size, spending its proportional share of the budget, can improve all its members by more than a factor 1+ε. For 0<ε≤1 this needs n of order d(d·log n+log(d/δ))/ε².
3. Every polling rule has, in some case, expected ratio at least 1+(0.828d−1)/(n+d+1).

**Scope.** d≥2; independent, truthful responses. If polling under-represents voters by at most a factor B, upper bounds multiply by B. The factor-d gap between 1 and 3 is open.

**Evidence.** Full proofs; each leave-one-out inequality checked on 1,200 random instances. On 352 French approval ballots (13 blank ones left out; d=16, n=400) the largest mean ratio was 1.154 (bound 1.424). Bound 2 is conservative: 1.57 at d=10, δ=0.05, n=10,000, and weaker than equal division at d=16, n=100.

**Closest work.** Brustle et al. (arXiv 2504.20508, Theorem 3.6) transfer core fairness from panel to population for Lipschitz costs with additive slack ε in group size and cost, using order (d·log(1/ε)+log(1/δ))/ε² people. Groups below an ε share are unprotected there. Here slack is purely multiplicative and utilities are unbounded, at an extra factor of about d. Log-welfare fairness, log barriers and leave-one-out are known tools.
