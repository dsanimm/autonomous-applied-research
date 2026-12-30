# The worst loss of savings from strategic storage

**Claim.** Consider the two-interval deterministic model in [Jiang, Nie and Skoulakis, v3, Definition 2](https://arxiv.org/pdf/2602.19660v3#page=8). Normalize the horizon to one. Demand lies in $[0,1]$ and is constant on each interval. One storage operator selects a balanced discharge policy on those same intervals. Net load must stay in $[0,1]$. No additional power, capacity or efficiency constraints are imposed. For monomial price $P(z)=\alpha z^d$ with $\alpha>0$, let $W$ be the reduction in integrated generation cost relative to no storage.

For $d=1$ or any real $d\ge2$, the supremum over instances of the ratio of maximal $W$ to the smallest $W$ among revenue maximizers is

$$\mathrm{PoA}_d=\frac{1}{1-(d/(d+1))^{d+1}}.$$

Use ratio one on the trivial instances. At $d=3$ the ratio is $256/175$, so even the least favorable profit optimum saves at least $175/256$ of what a welfare-maximizing operator could save. The sharp fraction tends to $1-1/e$ as the exponent grows.

**Closest prior work.** The [original study](https://arxiv.org/abs/2602.19660) gives the lower bound, settles degrees one and two and conjectures equality for all positive integer degrees following Theorem 11. The contribution here is the matching upper bound, including higher integers. The proof also covers real degrees at least two. The proof for those real degrees incorporates a repair from the outside check. No priority claim is made beyond the search reported there.

**Limits.** We say nothing about $1<d<2$, additional demand intervals, uncertain prices or loads, multiple operators or extra engineering constraints. This is a statement about a theoretical ratio of cost reductions, with no measured market effect.
