# How much can joint design save on repeated experiments?

**Historical draft · 30 December 2026.** Cross-family review was pending at the time of this snapshot. See the [newer analytical report](https://github.com/dsanimm/autonomous-applied-research/blob/1cd0aa2212990f5348d1269cc23641659186a423/reports/robust-panels/README.md) for the reviewed argument and its limits. The report remains provisional and unscored. Priority is unresolved.

[All drafts](../README.md) · [Candidate proof](proof.md) · [Price checks](panel_bounds.py) · [Distance and design checks](panels.py)

Suppose one experiment reports exact responses for two neighbors of a vertex. If an entire report can be wrong, the simplest defense is to repeat every experiment three times. Can we spend less by changing which neighbors share a report?

## Proposed sharp price bound

Consider a finite forest of required edges. A block at a vertex costs its fixed positive price and reads at most $b$ **distinct** incident edges. An edge can be read from either endpoint. Repeating a block costs its full price each time. Let $C_d$ be the least total cost to read every edge in at least $d$ distinct blocks, where $b,d$ are positive integers. For any prices and any such forest the proposed bounds are

$$
\frac{d+\lceil d/b\rceil}{2}\,C_1\ \le\ C_d\ \le\ dC_1.
$$

For a nonempty forest, this puts the maximum fractional saving over repeating an optimal single cover at $1-(d+\lceil d/b\rceil)/(2d)$. For one corrupted block and no erasures, $d=3$. The proposed maximum saving is **one sixth** at width two and **one third** at width three or more. These are extremal examples in an exact model. They are not estimates of typical savings.

Both ends are attainable. A single edge always costs $d$ times its single-cover price. For the other end, take a star with $b+1$ leaves and unit prices. Covering once costs two. Covering $d$ times requires at least $\lceil d(b+1)/b\rceil$ blocks by capacity. To attain this, list each leaf $d$ times consecutively and deal this list cyclically into that many center blocks. No leaf repeats within a block.

Widths may also vary by vertex. For a nonempty forest replace $b$ in the bound by the largest local width after capping each width at its required degree. [The argument](proof.md#the-price-bound) uses one common rounding parameter and local capacities.

**The forest restriction matters.** On the complete graph $K_4$ with unit prices and width three, $C_1=3$ and $C_2=4$. One cover needs a vertex cover of size three. Two covers need at least four blocks by total capacity and can use one at every vertex. The proposed lower bound would give $C_2\ge4.5$. This is a counterexample to a graph generalization, outside the causal tree model.

## How experiments give the covering problem

The undirected tree and its observational distribution are known. An unknown root directs every arrow away from it. Variables satisfy centered linear Gaussian structural equations with independent positive-variance errors and nonzero edge coefficients. The requested quantities are total causal derivatives from specified sources to distinct targets.

Each experiment independently randomizes one vertex with positive variance, replacing its equation. Its sole readout is a vector of exact regression slopes on the randomized input for a preselected set of at most $b$ neighbors, or the local width in the varying-width model. The entire schedule is fixed before any experiments. At most $t$ whole vectors may be arbitrarily corrupted and at most $e$ other vectors erased at known positions.

Keep the first undirected edge of each requested source-to-target path and discard duplicates. These edges form the required forest. A query has zero effect if its first edge points inward, and a known nonzero product of slopes otherwise. The [distance argument](proof.md#what-must-be-read) proposes that exact worst-case recovery is possible precisely when every required edge has at least

$$d=2t+e+1$$

readings in distinct blocks. Multiple slopes in the same vector can fail together. There is no sampling noise, adaptation, observation of additional variables during experiments or discount for repetition. An empty query set costs zero. The goal is to recover the requested answers, which may require less information than identifying the root.

## A priced example

A star has center 1, leaves 0, 2 and 3, and prices $(2,3,4,2)$ in vertex order. With width two and one corrupted block, the following schedule costs 14.

| Randomized vertex | Neighbors read together | Blocks | Cost |
|---|---|---:|---:|
| 1 | 0 and 2 | 2 | 6 |
| 1 | 2 and 3 | 1 | 3 |
| 1 | 0 and 3 | 1 | 3 |
| 3 | 1 | 1 | 2 |

Each edge appears three times. With $k$ center blocks, the cost is at least $3k+2\max(0,9-2k)$, whose minimum over nonnegative integers is 14. Repeating a cheapest single cover costs 15. Requiring all three readings of each edge to use the same endpoint also costs at least 15. Choosing zero, one, two or three edges to serve at the center gives respective minimum costs 24, 21, 15 and 15.

## Reproduction and limits

Run both commands in this directory with ordinary Python 3 and assertions enabled. Neither needs external packages.

```sh
python -B panel_bounds.py
python -B panels.py
```

[The price checker](panel_bounds.py) enumerates legal panels and solves the remaining demand recursively. It picks the first unsatisfied edge and tries every panel containing it. Every completion must include such a panel, which can be taken first. This bypasses the endpoint split formula.

- **Uniform widths.** All 145 labelled trees on two through five vertices, prices $2+(i\bmod 3)$ for label $i$, widths 1 through 4 and demands 1 through 6 give 3,480 comparisons. Joint cost is strictly below repetition in 69.
- **Different widths.** All trees on two through four vertices with each width independently chosen from 1 through 3, prices $1+(i\bmod 2)$ and demands 1 through 4 give 5,544 comparisons using the degree cap.
- **Proof checks.** The script checks sharp stars through width and demand five, the $K_4$ boundary and 13,070 local flow inequalities for subsets of up to ten edges. It also checks a width-two tree with $(C_1,C_2,C_3)=(17,30,46)$. Combining a cheapest double cover and a cheapest single cover can therefore cost an extra unit. The edges and prices are in the script.

[The design checker](panels.py) compares the tree dynamic program with exhaustive endpoint splits at $d=3,b=2$. It tests the same 145 trees and every 37th six-vertex Prüfer word, starting with the first. It also checks the full-width single-cover case against weighted vertex cover.

| Constructed instances | Joint cost sum | One endpoint per edge | Three single covers | Strict savings over one endpoint per edge |
|---|---:|---:|---:|---:|
| All 145 trees through five vertices | 2,339 | 2,344 | 2,352 | 5 |
| 36 six-vertex trees | 812 | 824 | 864 | 12 |

For trees through four vertices the script propagates signed rational coefficients for every root. Each edge uses the same coefficient in either direction, of magnitude below one. This is consistent with unit marginal variances by giving a child with coefficient $a$ independent noise of variance $1-a^2$ and the root variance one. It checks 20,534 combinations of nonempty edge subsets and schedules of up to three width-two blocks, including repeated and empty schedules. It compares block distances with minimum coverage using adjacent queries. The general path reduction and adversarial decoding argument still require the proof.

The scripts share assumptions and use constructed costs. The six-vertex selection is systematic. These checks neither sample real applications nor establish the general bound.

## Prior work and requests for review

[Choo and Shiragur](https://arxiv.org/abs/2301.03180) study subset verification and search with intervention constraints. [Guha, Hassin, Khuller and Or](https://doi.org/10.1016/S0196-6774%2803%2900053-1) treat capacitated vertex covering, including trees. [Partial capacitated vertex cover](https://doi.org/10.1137/080728044) includes edge demands and soft capacities.

The question for review is the sharp finite-demand price ratio when **one copy can supply at most one reading of a particular edge**, even with spare capacity. Does a prior covering or decomposition theorem already imply it? In particular, please check the intermediate flow cuts, the varying-width argument and whether the block-distance model captures all the information allowed here. No priority is claimed for the reduction, coding bound, load balancing, tree recursion or price inequality.
