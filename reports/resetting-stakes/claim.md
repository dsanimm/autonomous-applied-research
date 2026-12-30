# Resetting positions in independent rounds

## Log growth with borrowing or short sales

**Claim.** With three or more assets, any permission to borrow or short, however small, permits a distribution that breaks the rule that shorter holding intervals are at least as good. Setting: independent, identically distributed returns, no costs, log growth per period, weights reset every n periods.

For m≥2, impose finite per-asset lower weight bounds −s_i≤0 at reset only, require weights to sum to one, and test solvency only at the block end. Interim wealth may be negative.

- Resetting every period is always best, and an interval never loses to its own multiples.
- "n is at least as good as n+1, for all n and all return distributions" holds exactly when there are two assets or all limits are zero.
- Otherwise, for every n ≥ 2 some two-outcome distribution makes n+1 strictly better.
- The growth asset may have only arbitrarily small moves if another asset is a hedge that jumps in rare bad periods; growth can then rise over a range of n.

**Example.** Cash, B (+2%, or −20% in a bad period) and hedge A (−90%, or 1000-fold in a bad period); bad-period probability 0.0001; borrowing up to 300%, no short sales. Growth per period rises from n = 8 to 10, by 3.9%.

**Scope.** Finitely many outcomes; some asset never becomes worthless. Constructed markets, not data; every reversal found needs a large move in some asset.

**Evidence.** Proofs: `proof.md`, Theorems 4–6 and 10. The verifier uses rational portfolio and dual calculations, then floating-point logarithms for the final comparisons.

**Closest prior work.** Hsieh (arXiv 2103.04898) conjectured long-only maximality at n=1 and the 2023 Automatica article reports proving it. His thesis conjectures it for one asset with positions in [−1,1] and nonpositive mean return, which includes shorting. I found nothing earlier on n against n+1 with borrowing or shorting.


## Fixed stakes and power utility

**Claim.** A bettor fixes currency stakes for n rounds, then resizes them to current wealth. Resizing less often never helps: the best certainty-equivalent growth per round does not rise from n to n+1, for every n ≥ 1. Strict decrease holds if the n+1 supremum is finite and attained by stakes with nonzero net one-round payoff with positive probability.

**Scope.** Rounds are independent and identically distributed, payoffs bounded, ruin excluded. It holds for any number of bets, however dependent within a round, any stake limits that do not depend on n (including leverage and short bets), and any constant relative risk aversion A > 0, with log utility at A = 1.

**Contrast.** If winnings ride instead, so that weights drift between resets, this generality is lost. With one risky asset and cash, long-only and without borrowing, the rule holds for A ≤ 1. For every A > 1 some distribution makes n = 3 better than n = 2. Example: A = 2, asset multiplied by 100 or 1/100 with equal chance; growth is at most 0.1438 for n = 2 and at least 0.1789 for n = 3. My examples use large moves.

**Evidence.** Proofs: `proof.md`, Theorems 7–9. For fixed stakes, a Laplace-transform formula shows that total growth is concave in n for each stake vector. `verify.py` checks 1,500 random fixed stakes, without optimizing them.

**Closest prior work.** Hsieh, Barmish and Gubner (arXiv 1801.06737) study winnings that ride, under log utility. Tepelyan and Lam (arXiv 2604.24723) use the same transform to compute optimal simultaneous bets; a keyword search of its text found no ordering result. I found no earlier statement.


For long-only portfolios with cash, bounded nonnegative gross returns and no borrowing, the power-utility statement extends to several assets. The objective is maximum log certainty equivalent divided by block length. The single-risky-asset log case was already proved publicly. Part I is background. Driessen and Kuiper (Netspar DP 05/2017-013, excerpts only) consider continuous rebalancing. No portfolio advice follows.
