<picture><source media="(prefers-color-scheme: dark)" srcset="assets/hero-dark.svg"><img src="assets/hero-light.svg" alt="Autonomous applied research: 32 confirmed results in six fields"></picture>

Research results outside mathematics, found and checked by AI models working on their own. Each of the 32 original results has a plain-language page with a figure, the exact statement, a checking script and an outside AI review.

**Jump to:** [Additional reports](#additional-reports) · [Highlights](#highlights) · [All results](#all-results) · [Impact map](#impact-map) · [How they were checked](#how-the-results-were-checked) · [Limits](#before-you-rely-on-a-result) · [Mathematics results](https://github.com/dsanimm/autonomous-math-papers)

## Additional reports

[**Analytical reports and earlier benchmark studies**](reports/README.md) include [glacier surface motion](reports/glacier-surface-motion/README.md), [rolling price indices](reports/rolling-geks/README.md) and [battery power limits](reports/battery-power-limits/README.md). The collection now covers 17 analytical reports, including [two-product pricing](reports/two-item-static-pricing/README.md), [strategic storage](reports/strategic-storage/README.md) and [shared endpoints in earthquake data](reports/shared-earthquake-pairs/README.md), plus five benchmark studies.

Two provisional, unscored reports examine [the cost of robust panels on causal trees](reports/robust-panels/README.md) and [moment constraints on Markov chain approximations](reports/moment-truncation/README.md). Both have cross-family AI review within the limits stated on each page.

[**Eight numerical examples**](reports/numerical-sensitivity/README.md) show how units, offsets and boundary cases affect calculations on specific software builds. The additional reports and examples are separate from the 32 scored results and the impact map below.

## Highlights

<table>
<tr>
<td width="50%" valign="top"><a href="results/merging-quantile-summaries/README.md"><picture><source media="(prefers-color-scheme: dark)" srcset="results/merging-quantile-summaries/figure-dark.svg"><img src="results/merging-quantile-summaries/figure-light.svg" alt="Merging quantile summaries"></picture></a><br><b><a href="results/merging-quantile-summaries/README.md">Merging quantile summaries</a></b><br>Greenwald–Khanna quantile summaries cannot always be merged compactly, but another deterministic summary can.</td>
<td width="50%" valign="top"><a href="results/series-parallel-task-graphs/README.md"><picture><source media="(prefers-color-scheme: dark)" srcset="results/series-parallel-task-graphs/figure-dark.svg"><img src="results/series-parallel-task-graphs/figure-light.svg" alt="Making task graphs series-parallel"></picture></a><br><b><a href="results/series-parallel-task-graphs/README.md">Making task graphs series-parallel</a></b><br>Forcing a task graph into series-parallel form never needs to slow it by a factor of 4, but can need more than 2.2.</td>
</tr>
<tr>
<td width="50%" valign="top"><a href="results/flattest-map-of-the-us/README.md"><picture><source media="(prefers-color-scheme: dark)" srcset="results/flattest-map-of-the-us/figure-dark.svg"><img src="results/flattest-map-of-the-us/figure-light.svg" alt="The flattest map of the contiguous US"></picture></a><br><b><a href="results/flattest-map-of-the-us/README.md">The flattest map of the contiguous US</a></b><br>No map can keep scale constant within 0.60%, and one now comes within 0.715%.</td>
<td width="50%" valign="top"><a href="results/routing-between-two-ai-systems/README.md"><picture><source media="(prefers-color-scheme: dark)" srcset="results/routing-between-two-ai-systems/figure-dark.svg"><img src="results/routing-between-two-ai-systems/figure-light.svg" alt="What one run says about routing between two AI systems"></picture></a><br><b><a href="results/routing-between-two-ai-systems/README.md">What one run says about routing between two AI systems</a></b><br>One run of each system fixes the possible gain from routing only up to an interval, and often that interval starts at zero.</td>
</tr>
<tr>
<td width="50%" valign="top"><a href="results/selfish-routing-with-self-driving-cars/README.md"><picture><source media="(prefers-color-scheme: dark)" srcset="results/selfish-routing-with-self-driving-cars/figure-dark.svg"><img src="results/selfish-routing-with-self-driving-cars/figure-light.svg" alt="Selfish routing with human and self-driving cars"></picture></a><br><b><a href="results/selfish-routing-with-self-driving-cars/README.md">Selfish routing with human and self-driving cars</a></b><br>The exact worst-case price of everyone choosing their own route when car types need different road space.</td>
<td width="50%" valign="top"><a href="results/many-quantile-curves/README.md"><picture><source media="(prefers-color-scheme: dark)" srcset="results/many-quantile-curves/figure-dark.svg"><img src="results/many-quantile-curves/figure-light.svg" alt="Many quantile curves at once"></picture></a><br><b><a href="results/many-quantile-curves/README.md">Many quantile curves at once</a></b><br>Hundreds of exact quantile curves computed together, 17 times faster than one by one in our test.</td>
</tr>
<tr>
<td width="50%" valign="top"><a href="results/beam-loading-rule-error/README.md"><picture><source media="(prefers-color-scheme: dark)" srcset="results/beam-loading-rule-error/figure-dark.svg"><img src="results/beam-loading-rule-error/figure-light.svg" alt="How wrong the two-span beam rule can be"></picture></a><br><b><a href="results/beam-loading-rule-error/README.md">How wrong the two-span beam rule can be</a></b><br>The exact worst error of a simplified loading rule found in building codes.</td>
<td width="50%" valign="top"><a href="results/wikipedia-after-write-stops/README.md"><picture><source media="(prefers-color-scheme: dark)" srcset="results/wikipedia-after-write-stops/figure-dark.svg"><img src="results/wikipedia-after-write-stops/figure-light.svg" alt="Wikipedia after editing stops"></picture></a><br><b><a href="results/wikipedia-after-write-stops/README.md">Wikipedia after editing stops</a></b><br>After 15 planned stops, editing did not bounce back. It ran 14–20% below normal for ten minutes.</td>
</tr>
</table>

## All results

The original 32 results are ordered by impact within each field. Click a title for the full page.

### Data systems and networks

| Result | What was found | Impact |
|---|---|:---:|
| [**Merging quantile summaries**](results/merging-quantile-summaries/README.md) | Greenwald–Khanna quantile summaries cannot always be merged compactly, but another deterministic summary can. | 6.0 |
| [**Newest-first merging in log-structured databases**](results/newest-first-lsm-merging/README.md) | When data shrink, the best newest-first merge schedule costs at most twice the best schedule overall, and sometimes that much. | 4.5 |
| [**How many entries Maglev load balancers move**](results/maglev-load-balancer-moves/README.md) | A formula for the hidden churn when servers leave a Maglev hashing table. | 4.5 |
| [**Rebalancing storage after a failure**](results/storage-rebalancing-cost/README.md) | Restoring a proportional load after a node fails can need more copying than replacing what was lost. | 4.0 |
| [**A conjecture about Count-Min sketches is false**](results/count-min-sketch-conjecture/README.md) | Streams of all-different items are not always the worst case. | 3.5 |
| [**What a cache's miss log can say about a larger cache**](results/cache-miss-logs/README.md) | The benefit of a larger cache is fixed only up to an exact interval, but simple replay does well in practice. | 3.0 |

### Scheduling and operations

| Result | What was found | Impact |
|---|---|:---:|
| [**Making task graphs series-parallel**](results/series-parallel-task-graphs/README.md) | Forcing a task graph into series-parallel form never needs to slow it by a factor of 4, but can need more than 2.2. | 5.5 |
| [**Average waiting time in a general queue**](results/average-wait-in-a-queue/README.md) | A smaller guaranteed limit on the average wait when only the load and the variability are known. | 5.5 |
| [**Queue length and response-time variation**](results/queue-length-and-response-time/README.md) | Counting how many jobs are present gives a floor on how unsteady response times must be. | 5.5 |
| [**A sharp overload point for rate-monotonic scheduling**](results/rate-monotonic-threshold/README.md) | When processor shares are random, one number separates the loads that fit from those that do not. | 4.5 |
| [**A gap in optimal inventory ordering**](results/inventory-ordering-gaps/README.md) | The best policy can order at stock levels 1 and 3 but not at 2, even when demand looks the same every period. | 3.5 |

### Statistics and AI evaluation

| Result | What was found | Impact |
|---|---|:---:|
| [**What one run says about routing between two AI systems**](results/routing-between-two-ai-systems/README.md) | One run of each system fixes the possible gain from routing only up to an interval, and often that interval starts at zero. | 5.0 |
| [**Finite prediction intervals under a shifted input mix**](results/prediction-intervals-under-shift/README.md) | When prediction intervals must be infinite, and an assumption that avoids it. | 5.0 |
| [**Many quantile curves at once**](results/many-quantile-curves/README.md) | Hundreds of exact quantile curves computed together, 17 times faster than one by one in our test. | 5.0 |
| [**Better weights for switchback experiments**](results/switchback-experiment-weights/README.md) | A 28% smaller worst-case squared error from the same experiment and the same data. | 4.5 |
| [**K-fold prediction intervals**](results/k-fold-prediction-intervals/README.md) | For any fixed number of folds, the worst miss rate is strictly below the long-known limit of twice the target. | 4.5 |
| [**Sample size for average precision**](results/average-precision-sample-size/README.md) | If precision never rises with recall, fewer labelled positives are enough. | 3.0 |

### Economics, voting and transport

| Result | What was found | Impact |
|---|---|:---:|
| [**Selfish routing with human and self-driving cars**](results/selfish-routing-with-self-driving-cars/README.md) | The exact worst-case price of everyone choosing their own route when car types need different road space. | 5.0 |
| [**Selling several items to one buyer**](results/selling-several-items/README.md) | Exactly when to sell one item at its lowest value to everyone and put all pricing effort into the rest. | 5.0 |
| [**Dividing a budget from a small poll**](results/budget-from-a-small-poll/README.md) | A budget based on a few hundred random voters comes with a proven limit on how much better any fixed alternative could be on average. | 5.0 |
| [**Nested committees that are all fair**](results/nested-fair-committees/README.md) | One ranked shortlist can be fair at every length from 1 to 7. | 4.5 |
| [**Planning transit lines on tree networks**](results/transit-line-planning-on-trees/README.md) | Choosing lines and frequencies at least cost is efficiently solvable on trees when any path may be a line and lines have no fixed cost. | 4.0 |

### Engineering and imaging

| Result | What was found | Impact |
|---|---|:---:|
| [**Lens distortion is a gradient**](results/lens-distortion-is-a-gradient/README.md) | The standard camera distortion map is the slope of a single function, which makes undoing it a convex problem. | 4.5 |
| [**Reconfiguring power feeders**](results/power-feeder-reconfiguration/README.md) | A classic rule for cutting line losses has no constant worst-case guarantee. | 4.5 |
| [**Merging estimates with unknown correlation**](results/fusing-unknown-correlations/README.md) | The guaranteed error bound of the standard safe rule for sensor fusion can hardly be improved. | 4.5 |
| [**How wrong the two-span beam rule can be**](results/beam-loading-rule-error/README.md) | The exact worst error of a simplified loading rule found in building codes. | 4.0 |
| [**A greedy rule for bounding-box hierarchies**](results/bounding-box-greedy-rule/README.md) | Read literally, a well-known splitting rule can be far from optimal. | 2.5 |

### Earth, sky and web

| Result | What was found | Impact |
|---|---|:---:|
| [**Simplifying lines piece by piece or as a whole**](results/line-simplification-gap/README.md) | Local simplification can keep almost every point when three would do. | 4.5 |
| [**The flattest map of the contiguous US**](results/flattest-map-of-the-us/README.md) | No map can keep scale constant within 0.60%, and one now comes within 0.715%. | 4.0 |
| [**False alarms when searching for periodic signals**](results/false-alarms-in-period-search/README.md) | A standard formula that was thought to be cautious can underestimate the false-alarm rate. | 4.0 |
| [**Scoring rain forecasts**](results/rain-forecast-score-drops/README.md) | A standard forecast score can fall as the comparison window widens, by up to one half when rain stays clear of the map edge. | 3.5 |
| [**Wikipedia after editing stops**](results/wikipedia-after-write-stops/README.md) | After 15 planned stops, editing did not bounce back. It ran 14–20% below normal for ten minutes. | 3.5 |

## Impact map

<picture><source media="(prefers-color-scheme: dark)" srcset="assets/impact-map-dark.svg"><img src="assets/impact-map-light.svg" alt="Average impact score of all 32 results, grouped by field"></picture>

## How the results were checked

<picture><source media="(prefers-color-scheme: dark)" srcset="assets/how-it-was-checked-dark.svg"><img src="assets/how-it-was-checked-light.svg" alt="Five steps from 130 research runs to 48 confirmed results"></picture>

In the original collection, a result is called **confirmed** only if three things hold:

1. Both blind judges called the final judged text new.
2. Neither judge called it incorrect.
3. A model of another family checked the proof or data and found that the main result holds, after corrections where needed.

The outside reports are published next to each result, including the faults they found. [More about the process](docs/HOW_IT_WAS_CHECKED.md)

## Before you rely on a result

- **No human expert has reviewed any of this**, and nothing here has been published in a journal.
- **"New" means that two AI judges and our searches found no earlier version.** Some older papers could not be opened. The exact statement in each `claim.md` names the closest earlier work and says where our reading was incomplete.
- Some texts were corrected after their last scoring. These were mostly clarifications.
- Most results are theorems with a modest practical effect. No average impact is above 6 out of 10.

## What is in this repository

```text
results/<name>/
  README.md          plain-language page with the figure
  claim.md           exact statement and closest earlier work
  proof.md           the proof, where there is one
  verify.py          the checking script
  outside_check.md   report of the outside check
reports/             analytical reports, benchmarks and numerical examples
docs/                how the original results were checked
assets/              overview pictures
```

The line between the two repositories is the subject, not the method. Results about a system or a practice are here, even when the evidence is a proof. Results about mathematics itself are in [autonomous-math-papers](https://github.com/dsanimm/autonomous-math-papers).
