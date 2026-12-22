**Question.** Gupta, Khodabakhsh, Mortagy and Nikolova (Math. Programming 2022, arXiv 1909.04759, Section 7) list as open the "analysis for the iterative deletion of the min-flow edge (introduced by Shirmohammadi and Hong)". This feeder-reconfiguration heuristic closes all lines, then repeatedly opens the non-bridge line with least current until a tree remains. The rule goes back to Merlin and Back (1975), who test it on examples and give no loss factor.

**Setting.** Connected network, one source, fixed load currents, resistances r>0, all lines switchable, loss = Σr·f². n = nodes, k = lines−n+1 loops.

**Claim (partial answer).**
1. For every p≥2 and δ>0 there is a planar network with nonnegative loads and k=p=n−2 where the heuristic's loss exceeds (p−δ) times optimal, with a unique smallest current at every step. So no constant-factor guarantee exists. The ratio is also unbounded with identical lines and positive loads at every node except the source.
2. Its loss is always at most 2^k times the meshed-network loss, hence at most 2^k times optimal (loads of any sign).

The gap between k and 2^k stays open. Hill-climbing for k=2–5 never found more than k+1 times the meshed loss; that k+1 is the true limit is only a conjecture.

**Evidence.** Proof; exact rational checks for p=2..12 (p=12: ratio above 11.99). The family uses low-resistance ties to approach the factor p; with six feeders and ties at 1/12 of the smallest feeder resistance, the ratio is still at least 4.58. On the public 33-bus feeder (MATPOWER case33bw, all 37 lines closed at the start, fixed currents proportional to the active loads) the heuristic is optimal.

**Closest work.** Gupta et al. prove an expected factor k+1 for a randomized deletion rule and n for shortest-path trees, nothing for this rule; their edge-removal identity already shows it is optimal for one loop. Wallisch et al. (arXiv 2607.07600) do not analyse it.

**What changes.** In this fixed-current model, engineers using this rule cannot cite a constant worst-case loss factor for it.
