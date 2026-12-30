# Two products separate the guarantees for static prices

**Claim.** For every integer $k\ge2$, the two quantities $\tau_k$ and $\hat\tau_k$ defined in [Theorems 9 and 10 of Chawla, Dang, Huang and Wang](https://arxiv.org/pdf/2505.16054#page=14) satisfy $\hat\tau_k<\tau_k$. The [proof](proof.md) gives the definitions, the stationary-point argument, the finite certificate and the uniform large-supply bound.

In their multi-unit prophet setting, a seller chooses item prices before seeing the buyers' realized values. The comparison is expected welfare against an allocation with full knowledge. For one product with $k$ copies, $\tau_k$ is tight. For two products with $k$ copies each and buyers who want at most one item, the cited construction gives examples where no static pricing achieves more than $\hat\tau_k+\varepsilon$, for any chosen positive slack. Choosing slack smaller than the separation establishes a strictly worse worst-case guarantee.

**Limits.** This does not give the optimal two-item value, the asymptotic size of the gap, or a revenue guarantee. The [certificate](cert_hints.json) provides untrusted trial points for $2\le k\le4999$. The minimum of the calculated lower-bound expressions in that finite range is about $9.31447\times10^{-5}$ at $k=4999$. The strict proof for $k\ge5000$ gives no uniform positive gap.

**Priority.** The authors [posed this comparison](https://arxiv.org/abs/2505.16054) and reported numerical evidence. [A later construction](https://arxiv.org/pdf/2611.35365#page=14) concerns growing item counts. The [referee](outside_check.md) found no earlier resolution in the sources checked. Conference and citing-paper coverage is incomplete. Neither peer review nor priority is claimed.
