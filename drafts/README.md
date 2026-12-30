# Open review drafts

**Provisional · unconfirmed · unscored.** All three drafts await independent cross-family scrutiny and priority review. They sit outside the reviewed reports and scored results. The scripts check particular calculations and examples. Passing them does not establish a proof, novelty or performance in practice.

- [**Robust panels on causal trees**](robust-panels/README.md) asks how much a joint design can save over repeating the cheapest single cover. The proposed sharp price bound assumes a forest, exact neighbor responses and failures of whole panels. A four-vertex counterexample rules out extending the same lower bound to all graphs.
- [**Truncating a Markov chain’s step count**](moment-truncation/README.md) proposes an endpoint construction for preserving moments and an accuracy bound for grids with an 11-row band. It distinguishes weights fixed across all chains from weights chosen for one chain. It makes no runtime comparison.
- [**Tied ranks under a common distribution**](tied-ranks/README.md) asks how often a nominal 5% normal approximation can reject under a common law. With both groups growing, the proposed worst-case iid limits are **21.60795%** for [variable group sizes](tied-ranks/imbalance.md) and **5.30491%** for equal sizes. Uniformly allocating labels on a fixed pool can reach **26.03%** in the limit. The iid law may change with sample size. These bounds say nothing about how common such data are.

Each draft includes its assumptions, argument, runnable checks and questions for reviewers. Counterexamples and references to prior results under the same assumptions are particularly useful.
