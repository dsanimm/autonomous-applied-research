# Research drafts and review status

**Provisional and unscored.** Every draft here is AI generated and has had no human peer review. A second AI model family has checked every January 2027 draft, found that the main results hold, and asked for corrections that have been made (one draft needed none). Several proof steps written during those corrections have had only one reader. Priority is unresolved throughout. The scripts check particular calculations and examples. Passing them does not establish a proof, novelty or performance in practice. Counterexamples and earlier sources are particularly useful.

## Manuscripts, January 2027

Each overview says what was already known and names the papers that could not be opened.

| Draft | Proposed result |
|---|---|
| [Distillation heat](distillation-heat/README.md) · [PDF](distillation-heat/paper.pdf) | With constant relative volatilities, no network of columns needs less total heat than the fully coupled one |
| [Expected route loads](expected-route-loads/README.md) · [PDF](expected-route-loads/paper.pdf) | Making each route's expected demand fit the vehicle costs less than three times the optimum, and three cannot be lowered |
| [Wind coherence](wind-coherence/README.md) · [PDF](wind-coherence/paper.pdf) | At every positive frequency, the Frøya (NPD) two-point coherence formula cannot hold for any wind field, whatever the phase |
| [Online lot sizing](online-lot-sizing/README.md) · [PDF](online-lot-sizing/paper.pdf) | No deterministic online rule with holding and delay costs can guarantee less than 1 + 2cos(2π/7) times the optimum |
| [Monetary-unit sampling](monetary-unit-sampling/README.md) · [PDF](monetary-unit-sampling/paper.pdf) | After an error-free systematic sample of size n, the safe limit grows like √n intervals, so the usual factor 3.0 is not valid in general |
| [NDCG with reciprocal ranks](ndcg-reciprocal-rank/README.md) · [PDF](ndcg-reciprocal-rank/paper.pdf) | With discount 1/r, NDCG does not consistently tell all different rankers apart |
| [Several objects and cash](shared-object-guarantees/README.md) · [PDF](shared-object-guarantees/paper.pdf) | Tight upper guarantees split object by object exactly when at most two objects vary |
| [Knockout draws](knockout-draws/README.md) · [PDF](knockout-draws/paper.pdf) | No balanced knockout without a draw always respects team strength for eight or more teams |
| [Slope correlation length](slope-correlation-length/README.md) · [PDF](slope-correlation-length/paper.pdf) | When a finite correlation length makes slope failure likelier than uniform strength does. This sharpens an effect already documented |
| [Quota and population monotonicity](apportionment-quota-population/README.md) · [PDF](apportionment-quota-population/paper.pdf) | For which numbers of states and seats both can hold. The failure for four states was already public at 8 and 24 seats. The exact cut-offs appear new |
| [Two-level apportionment](two-level-apportionment/README.md) · [PDF](two-level-apportionment/paper.pdf) | When seats can be added one by one without breaking quota for groups or members. Fang (December 2026) already reported failure for four or more pairs, and the upper bound goes back to Tijdeman (1980) |
| [Water hammer in series pipes](water-hammer-series/README.md) · [PDF](water-hammer-series/paper.pdf) | In lossless theory no fixed multiple of the Joukowsky head bounds the head for all time after an instant closure |
| [Newton cycles](newton-cycles/README.md) · [PDF](newton-cycles/paper.pdf) | Undamped Newton steps can cycle for ever on a sum of fourth powers |

## Shorter drafts, January 2027

| Draft | Kind of evidence |
|---|---|
| [When can a reservoir schedule be optimised without false optima?](reservoir-storage/README.md) | Proof and finite checks |
| [Do late trains get cut short, and does it matter for punctuality?](train-cancellations/README.md) | Measurement on public timetable data |
| [Can two teams always share a ground in a double round robin?](ground-sharing/README.md) | Proof and finite checks |
| [Does a sliding, spinning body always end the same way?](sliding-spinning-body/README.md) | Proof and finite checks |
| [The best order for pairwise group tests](group-testing-order/README.md) | Proof and finite checks. Partly public already |
| [A smaller constant in the outlier test for reversible Markov chains](chain-outlier-test/README.md) | Proof and finite checks |
| [When is the locking threshold of a yarn exact?](yarn-locking/README.md) | Proof and finite checks |
| [When must a shortest picker tour walk a subaisle twice?](picker-routing/README.md) | Proof and finite checks. Partly public already |
| [The fewest satellites for n-fold coverage of the whole Earth](satellite-coverage/README.md) | Proof and finite checks |
| [How wrong can the Bath area target be?](heat-exchanger-area/README.md) | Proof and finite checks |
| [Minimum-width cycle bases in periodic timetabling are hard to find](timetable-cycle-bases/README.md) | Proof and finite checks |
| [A conjectured blocking formula fails for non-renewal arrivals](blocking-non-renewal/README.md) | Proof and finite checks |
| [No player-wise bound between two nucleolus cost shares](nucleolus-gap/README.md) | Proof and finite checks. Same general answer as the next row |
| [The nucleolus gap in vehicle routing depends on tour capacity](nucleolus-gap-routing/README.md) | Proof and finite checks |
| [Levelling is optimal for container bays of up to four stacks](container-relocation/README.md) | Proof and finite checks |
| [How sharp can a circuit of identical separators be?](separation-circuits/README.md) | Proof and finite checks |
| [When do tight guarantees of a sum split into components?](component-guarantees/README.md) | Proof and finite checks. For finitely many types it follows from Hirai (2006) |
| [When does blind retrial block less than joining the least loaded?](retrial-blocking/README.md) | Proof and finite checks |
| [A transmittance limit for two-material coatings at fixed thermal noise](coating-noise/README.md) | Proof and finite checks |
| [Which pairwise well-formed substitutions are automorphisms of F3?](pairwise-substitutions/README.md) | Proof and finite checks |

## Earlier drafts, December 2026

The panel and moment drafts below are historical snapshots from 30 December 2026, when cross-family review was pending. Both have since received independent mathematical review by another AI family. See the linked reports for the precise scope. The tied-rank draft has since been checked by another AI family, which found that its main results hold. Priority remains unresolved for all three. None has had human peer review.

- [**Robust panels on causal trees**](robust-panels/README.md) asks how much a joint design can save over repeating the cheapest single cover. The proposed sharp price bound assumes a forest, exact neighbor responses and failures of whole panels. A four-vertex counterexample rules out extending the same lower bound to all graphs. [Read the newer panel report](https://github.com/dsanimm/autonomous-applied-research/blob/1cd0aa2212990f5348d1269cc23641659186a423/reports/robust-panels/README.md).
- [**Truncating a Markov chain’s step count**](moment-truncation/README.md) proposes an endpoint construction for preserving moments and an accuracy bound for grids with an 11-row band. It distinguishes weights fixed across all chains from weights chosen for one chain. It makes no runtime comparison. [Read the newer moment report](https://github.com/dsanimm/autonomous-applied-research/blob/1cd0aa2212990f5348d1269cc23641659186a423/reports/moment-truncation/README.md), including center-column checks added after review.
- [**Tied ranks under a common distribution**](tied-ranks/README.md) asks how often a nominal 5% normal approximation can reject under a common law. With both groups growing, the proposed worst-case iid limits are **21.60795%** for [variable group sizes](tied-ranks/imbalance.md) and **5.30491%** for equal sizes. Uniformly allocating labels on a fixed pool can reach **26.03%** in the limit. The iid law may change with sample size. These bounds say nothing about how common such data are.
