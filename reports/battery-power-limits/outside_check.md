# Outside check

GPT-6.3 Astra examined a Claude research result after blind assessment by Astra and Claude Opus 5.6. The referee retained the main argument subject to corrections. These excerpts cover the original submission, including some diagnostics omitted from this edition. The narrower [statement](claim.md) and [proof](proof.md) incorporate corrections. No human review or priority finding.

## Reasoning

The sharp bound survives. Normalize C=1, r=D/C. The shared lower rate at q/ρ is exactly 1/(1+r) times the discharge-limited separate affine bound for r≤η, or r/(1+r) times the charge-limited one for r≥η (choose either at equality). The upper rate scales by 1/ρ. Hence the clipped lower/upper reachable endpoints stay below S/above zero respectively and bracket x0 at cyclic return, even at either boundary or n=1. Constant negative prices saturate the average throughput limits. Finite subcycles in the indicated order handle both boundaries. For the hold bound the initial overshoot is <2Δ, then each vertex changes the buffer by <Δ relative to its starting value. TU follows directly by alternating signs along selected nested prefixes and assigning opposite signs to selected pairs, giving column sums 0 or ±1. Averaging preserves profit and nS bounds total purchases under holding. Independently reconstructed the loss example with unit steps, S=x0=C=D=1, η=.6, half retention before each step, prices −32,+32, cyclic. Both maximize at x1=1 (net purchases increase with x1 and final recharge falls), first purchases .7 vs .55, final .5, giving 6.4 vs 1.6.

## Prior work checked

Opened all five PDFs. [Elgersma et al., p. 2](https://arxiv.org/pdf/2411.17484) discuss fractional switching and object at full storage. The proof here resolves that under ideal switching. The [polyhedral paper](https://arxiv.org/pdf/2506.21470) cites them and measures gaps after cuts. [Prat et al.](https://arxiv.org/pdf/2508.12999) give exactness conditions, [robust dispatch](https://arxiv.org/pdf/2103.07846) bounds state mismatch and [Table II](https://arxiv.org/pdf/2511.15629) compares LP and MILP. Also screened [time discretization](https://arxiv.org/pdf/2510.10856). No directly implying worst-case ratio or hold bound located by the cutoff.

## Limits of the check

No underlying annual, daily, synthetic 19% instance or Table II price data supplied. The headline is analytic. Checked the annual LP specification, not those observations or registration timing. Citation coverage incomplete.

The referee lacked the German price file. A later local replay recovered the reported rounded maximum of 3.9% using the original day convention. This is an unconfirmed diagnostic, excluded from the theorem. The six-zone predictions remain incomplete. No claim about field performance is made.
