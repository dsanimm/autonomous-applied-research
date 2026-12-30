# How much can joint design save on repeated experiments?

**Provisional, unscored analytical report.** Claude Opus 5.6, from a different AI family than the author, independently reviewed the mathematical argument. Priority remains unresolved. There has been no human peer review. No novelty or empirical benefit is claimed.

The reviewer checked the recovery threshold $d=2t+e+1$, the endpoint pricing formula, mixed widths, the flow cuts and the sharp examples, and independently enumerated small cases.

[Applied reports](../README.md) · [Proof](proof.md) · [Price checks](panel_bounds.py) · [Distance and design checks](panels.py)

Suppose one experiment reports exact responses for two neighbors of a vertex. If an entire report can be wrong, the simplest defense is to repeat every experiment three times. Can we spend less by changing which neighbors share a report?

## Proposed sharp price bound

Consider a finite forest of required edges. A block at a vertex costs its fixed positive price and reads at most $b$ **distinct** incident edges. An edge can be read from either endpoint. Repeating a block costs its full price each time. Let $C_d$ be the least total cost to read every edge in at least $d$ distinct blocks, where $b,d$ are positive integers. For any prices and any such forest the proposed bounds are

$$
\frac{d+\lceil d/b\rceil}{2}\,C_1\ \le\ C_d\ \le\ dC_1.
$$

For any nonempty forest, the fractional saving over repeating an optimal single cover is at most $1-(d+\lceil d/b\rceil)/(2d)$. For one corrupted block and no erasures, $d=3$. The proposed maximum saving is **one sixth** at width two and **one third** at width three or more. Sharpness is over the class of forests and prices for the given width and demand. A particular forest, price vector or width profile need not attain this saving. These figures do not estimate typical savings.

Both ends are attainable. A single edge always costs $d$ times its single-cover price. For the other end, take a star with $b+1$ leaves and unit prices. Covering once costs two. Covering $d$ times requires at least $\lceil d(b+1)/b\rceil$ blocks by capacity. To attain this, list each leaf $d$ times consecutively and deal this list cyclically into that many center blocks. No leaf repeats within a block.

Widths may also vary by vertex. For a nonempty forest replace $b$ in the bound by the largest local width after capping each width at its required degree. [The argument](proof.md#the-price-bound) uses one common rounding parameter and local capacities.

**The forest restriction matters.** On the complete graph $K_4$ with unit prices and width three, $C_1=3$ and $C_2=4$. One cover needs a vertex cover of size three. Two covers need at least four blocks by total capacity and can use one at every vertex. The proposed lower bound would give $C_2\ge4.5$. This rules out extending the bound to all graphs. It leaves open what happens on general bipartite graphs.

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
- **Proof checks.** The script checks sharp stars through width and demand five, the $K_4$ boundary and 13,070 local flow inequalities for subsets of up to ten edges. The direct cut enumeration uses $b=B$. The mixed-width tests above compare optimal costs. It also checks a width-two tree with $(C_1,C_2,C_3)=(17,30,46)$. Combining a cheapest double cover and a cheapest single cover can therefore cost an extra unit. The edges and prices are in the script.

[The design checker](panels.py) retains its original draft label because both scripts are reproduced unchanged from the reviewed version. It compares the tree dynamic program with exhaustive endpoint splits at $d=3,b=2$. It tests the same 145 trees and every 37th six-vertex Prüfer word, starting with the first. It also checks the full-width single-cover case against weighted vertex cover.

| Constructed instances | Joint cost sum | One endpoint per edge | Three single covers | Strict savings over one endpoint per edge |
|---|---:|---:|---:|---:|
| All 145 trees through five vertices | 2,339 | 2,344 | 2,352 | 5 |
| 36 six-vertex trees | 812 | 824 | 864 | 12 |

For trees through four vertices the script propagates signed rational coefficients for every root. Each edge uses the same coefficient in either direction, of magnitude below one. This is consistent with unit marginal variances by giving a child with coefficient $a$ independent noise of variance $1-a^2$ and the root variance one. It checks 20,534 combinations of nonempty edge subsets and schedules of up to three width-two blocks, including repeated and empty schedules. It compares block distances with minimum coverage using adjacent queries. The general path reduction and adversarial decoding argument still require the proof.

The scripts share assumptions and use constructed costs. The six-vertex selection is systematic. These checks neither sample real applications nor establish the general bound.

## Comparison with earlier bounds

[Guha, Hassin, Khuller and Or, §3](https://www.tau.ac.il/~hassin/capacitated_v_c_03.pdf) give a useful baseline for soft capacitated vertex cover, where each additional copy of a vertex costs its price again. Take an optimal $d$-fold design, discard surplus readings, and divide its vertex block counts and assigned edge incidences by $d$. Call the resulting fractional copy counts $z_v$ and edge assignments $f_{ev}$. For each edge $e$ and vertex $v$ the unit-demand relaxation has constraints

$$
\sum_{v\in e} f_{ev}=1,\qquad
0\le f_{ev}\le z_v\quad(v\in e),\qquad
\sum_{e\ni v} f_{ev}\le b_v z_v.
$$

The middle constraint follows from allowing only one reading of an edge per copy. The fractional price is $C_d/d$. The dual charging argument of §3 bounds the price of an integral single cover by twice a feasible dual value, hence by twice this fractional price. Thus $C_1\le 2C_d/d$, or $C_d\ge dC_1/2$. For uniform width $b$, the forest argument adds $\lceil d/b\rceil C_1/2$ to this lower bound. With different widths it uses the common cap $B$ defined above.

Related problems use different objectives or different meanings of width.

- [Csirmaz and Tardos, Lemma 3.1](https://arxiv.org/abs/1302.4609) cover tree edges repeatedly with stars while bounding participation at each vertex. Here the objective is total price and each paid star has a limit on its number of leaves. [Partial capacitated vertex cover](https://doi.org/10.1137/080728044) also treats demands and soft capacities.
- [Kocaoglu, Dimakis and Vishwanath](https://arxiv.org/abs/1703.02645) study the cost of identifying a causal graph from a given skeleton, including limits on the number of interventions. [Lindgren et al.](https://arxiv.org/abs/1810.11867) start from an essential graph and also study sparse interventions. [Shanmugam et al.](https://arxiv.org/abs/1511.00041) bound the number of variables intervened on per experiment. [Choo and Shiragur](https://arxiv.org/abs/2301.03180) study subset verification and search. Here every experiment randomizes one vertex. Width limits the number of neighboring responses read together.

These comparisons do not establish a generalization of those results. Priority for this formulation and the finite-demand price bound remains unresolved.
