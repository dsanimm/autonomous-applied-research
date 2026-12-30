# When rolling GEKS splices disagree

**Reviewed scope · 30 December 2026 · Exact cycle results and descriptive scanner evidence.** All rates below are in log points (100 times a natural log change). One annual log point is about one percentage point for small changes.

**Practical decision.** Movement and recalculated mean differed by about **0.11** in a typical category's annual rate at either window. The intervals span the study tolerance of 0.10. Across 18 new categories from the same retailer and years, the typical range across seven methods was **0.54** for 13 months and **0.65** for 25 months. An office choosing among all seven at that tolerance has reason to check its own data. The narrower pairwise question remains unresolved. The data do not identify the least biased splice, establish cumulative drift in stores or measure an effect on headline inflation. The 0.10 tolerance is a study assumption.

## Proved in proof.md

With a time-reversible bilateral log index P, define S_j as the sum of P(t−j,t) over an exactly repeating cycle of L months. For a window of W months the recalculated splice linked m months back drifts by (S_m+S_{W−m})/W in logs per cycle. Movement and window therefore agree in cycle drift. Their levels can differ over a finite sample.

The recalculated mean drifts by 2 sum(S_j, j=1,...,W−1)/[W(W−1)]. This is also the drift of the published window and half moving averages (half for odd W) and the triangular average of the published mean. Individual published months can follow different trends under fixed lags. For annual repetition and W=13 or 25, the mean group has zero cycle drift and movement and window retain 1/W of the monthly chain's drift.

A two-product GEKS–Törnqvist construction makes every S_j for 1≤j<W positive for any fixed W≥2 with L≥max(3,2W−1). Repetition makes the index unbounded even with fixed nonnegative mixtures of lags. For W=13 and 25, this construction with every S_j positive uses at least 25 and 49 months respectively. Unboundedness for published mixtures refers to an unbounded average and hence an unbounded sequence.

## How large with stockpiling?

In §6 a single product goes on sale every 3–12 months. Buyers advance 25–75% of the next one to three months' purchases, with no change in total consumption. Discounts are 10–40% and the regular expenditure share is 5–50%. The table gives absolute annualized cycle drift, 1200 |D|/L. Medians and 10th–90th percentiles are numerical across 1,392 equally weighted settings per window. They describe parameter sensitivity, not a population of shoppers. Maxima are sharp over the continuous parameter bounds at the specified integer periods and storage horizons.

| Splice | 13 median (10–90%) | 13 max | 25 median (10–90%) | 25 max |
|---|---:|---:|---:|---:|
| Movement and recalculated window, each | .094 (0–.498) | 2.829 | .035 (0–.212) | 1.226 |
| Recalculated half | .049 (0–.441) | 2.829 | .025 (0–.212) | 1.226 |
| Recalculated mean, published window, half and mean, each on the scale above | .007 (0–.068) | .472 | .000 (0–.014) | .131 |

The recalculated half splice can also drift upward. It does so for 11 of 29 cycle and storage-horizon combinations at W=13 (up to +1.77 annual log points) and 4 at W=25. The other reported cycle rates never rise in this model. At W=25 the mean group is exactly zero in 816 of 1,392 settings, explaining its grid median. With W=13, L=5 and k=2, all seven cycle rates are negative on the stated averaging scales.

The largest absolute drifts are downward at the largest discount, share and stock-up fraction. For 13 months the sale comes every five months and buyers draw from two future months. For 25 months these counts are three and one for movement, window and half, seven and three for the mean group. Direct rolling calculations agree within 4.2×10⁻¹⁷ log units per cycle on the registered controls.

## Scanner evidence (numerical)

**The earlier eight held-out categories did not support applying the formulas to real data.** The frozen loader stopped on blank values in crackers (wcra). Its replacement then encountered missing months. Compressing October–December 1994 out of that calendar produced a post-change pass on all four cutoffs. P1, P2 and P3 each reached exactly 6/8 using unrounded chain changes. The median absolute gap fell from .345 to .212. The largest 13-month gap (+1.37 for frozen dinners) had the opposite sign to the chain discrepancy (−2.09). Omitting the failed category instead gives 5, 6 and 5 successes and medians .192 and .291. The original eight-category test was incomplete as registered. Neither calculation verifies the periodic model.

**The fresh test also failed overall.** We downloaded all 19 remaining movement CSV archives listed by Kilts. Each UPC's monthly price is total sales value divided by units across stores, using positive sales with OK=1 and calendar months by the week's fourth day. We used matched items in each bilateral. The longest continuous spans retained for cereals, cookies, soft drinks and snack crackers were 66, 62, 59 and 62 months. Shampoo had only 37 consecutive months and was excluded by the 48-month rule. The 18 eligible series span 59–93 months. All had at least one common item for every pair of months.

For the original predictions, compare the average log level in the last 12 months for each splice. A is the average of movement and recalculated window. B averages recalculated mean and the three published splices. The gap is A minus B. Recalculated half is outside both groups. At W=13 the first three predictions needed 14 of 18. Intervals are 95% Wilson intervals.

| Prediction | Result | Outcome |
|---|---:|---|
| P1. Range within B below absolute gap | 15/18 (61–94%) | Pass |
| P2. Gap has sign of monthly chain minus full GEKS | 12/18 (44–84%) | Fail |
| P3. Movement and window closer than absolute gap | 12/18 (44–84%) | Fail |
| P4. Smaller median absolute gap at 25 months | .374 → .283 | Pass by point estimate |

The paired change in medians was −.091 (−.345 to +.194). The absolute gap shrank in 10 of 18 categories. On continuously sold products P2 fell to 9/18 and P4 failed, with a change of +.0005 (−.163 to +.111). These end-level gaps differ from the annual rates an office publishes.

P2 was a conjecture even for repeating data. In §6 with W=13, L=7 and k=2, movement and window have zero cycle drift while the mean group has −C/78. The gap therefore trends upward even though the chain drifts by −C. Full-sample GEKS has no cycle trend on repeated data. This sign reversal survives arbitrarily many cycles.

### Annual rates, all dates from month 37 onward

Each entry is the median across categories of the within-category median over dates, with a 95% percentile interval from 10,000 whole-category resamples. The last row takes paired differences first.

| Annual log points | 13 months | 25 months |
|---|---:|---:|
| All seven, highest minus lowest | .540 (.354–.733) | .647 (.506–.887) |
| Excluding recalculated half | .514 (.327–.677) | .632 (.506–.880) |
| Absolute movement minus recalculated mean | .105 (.088–.229) | .110 (.046–.137) |
| Seven-way range on continuously sold UPCs | .402 (.256–.696) | .356 (.247–.670) |
| All-product range less continuous-product range | .117 (.066–.177) | .264 (.140–.399) |

The peak spreads were 4.428 in bathroom tissues in November 1996 (published half to recalculated window) and 4.450 in frozen entrées in March 1996 (published window to movement), respectively. The continuous products accounted for a median 52% of spending. The smaller median spreads could reflect selection as well as turnover. Peak spreads on the continuous set were larger, 4.543 and 6.755. In a descriptive check after review, the published window splice was one endpoint at the peak in 15/18 and 17/18 all-product categories. These counts do not identify what drives the median. The seven-way median spread within a category rose at 25 months in 15/18 categories, even as P4 passed. Splice sensitivity persists even on that fixed set.

**Sensitivity to the tolerance.** At an illustrative 0.50 log points the seven-way interval straddles the margin at 13 months and barely clears it at 25 months. Both movement–mean intervals lie below it. This comparison is post hoc. [Chessa (2023), p. 20](https://www.isi-next.org/media/abstracts/ottawa-2023_772473ea5ae1bbe86bed356779241963.pdf) discusses a 0.5 percentage-point class-level margin for method changes. The [EU definition, Article 2(21)](https://eur-lex.europa.eu/legal-content/EN/TXT/?uri=CELEX:32016R0792) uses percentage points in any period. It does not set a threshold for our median log differences.

Median absolute differences from retrospective full-sample GEKS rates, in the same units, follow. Full GEKS uses future data and is not ground truth.

| Splice | 13 months | 25 months |
|---|---:|---:|
| Movement | .565 (.375–.761) | .421 (.317–.555) |
| Recalculated window | .546 (.347–.842) | .422 (.324–.552) |
| Recalculated half | .661 (.325–.867) | .378 (.310–.609) |
| Recalculated mean | .536 (.313–.778) | .416 (.304–.554) |
| Published window | .516 (.358–.771) | .678 (.451–.904) |
| Published half | .545 (.398–.786) | .444 (.292–.597) |
| Published mean | .551 (.314–.792) | .405 (.323–.555) |

Intervals describe stability across categories in one historical chain. Shared shocks, multiple comparisons and limited coverage prevent a population interpretation. Purchases do not reveal household inventories. The scanner comparison tests practical extrapolations, not the mathematical identities.

## What was already known

[Fox, Levell and O'Connell, §5](https://martinoconnell85.github.io/Mywebsite/Multilateralprices_JBES2025.pdf) found small changes in median monthly CCDI bias across splices over 178 categories and 96 months. At 25 months, movement gave −0.02 percentage points and mean and half −0.01 relative to the full series. Their finding of relative stability is compatible with our small pairwise difference. We compare absolute annual differences, and the seven-way range includes published links. Their evidence on product churn and weak association with price promotion frequency further limits a stockpiling interpretation.

[Von Auer (2025), Table 3](https://www.econstor.eu/bitstream/10419/313732/1/ROIW_ROIW12682.pdf) already tested stockpiling and other quantity responses. In the overshooting column labelled 12, movement and window gave −0.80% and −0.78%. Mean and direct mean were also close in the working paper (−0.34% and −0.35%). Those finite simulations allow different endpoints. Our equality is exact for full cycles of repeating inputs and does not explain that 0.02-point difference. The designs and units differ. Drift, splice definitions, averaging and longer windows all have precedents. The candidate contribution is the boundary cancellation, exact cycle rates, unbounded example and conditional storage bounds. Priority remains unresolved as detailed in prior.md.

Data acknowledgement and rerun instructions. [Dominick's, Kilts Center for Marketing at the University of Chicago Booth School of Business](https://www.chicagobooth.edu/research/kilts/research-data/dominicks), for academic research. See the [protocol](protocol.md) and [instructions](README.md) to repeat the summary calculations or load authorized monthly inputs.
