**Setting.** One item, periodic review, zero lead time, full backlogging, zero terminal value, discount α. Each period: order at most B units (positive integer) at fixed cost K ≥ 0; independent demand D ≥ 0 occurs; a convex cost is charged on ending inventory.

**Question.** Gallego and Scheller-Wolf (2000) and Chan and Song (2003) raised the question, and the latter pursued the conjecture, that the inventory levels where ordering is optimal form one interval. Rossi, Chen and Tarim (EJOR 2024) gave a counterexample with four different demand distributions, leaving open which restrictions restore the property.

**Result.**
1. Identically distributed demand does not. With three periods, α=1, B=3, K=5, unit holding cost 1, backlog cost 7, and demand 2 (probability 19/20) or 8 (1/20), ordering is strictly optimal at inventory 1 and 3, not 2. Exact arithmetic gives i.i.d. counterexamples, mean demand below B, for T=3–24, 28, 32, 36, 40, 44 (α=1) and T=3 (α=0.9, 0.95).
2. Three periods is the minimum. For T ≤ 2 the strictly-optimal ordering set is always one interval, unbounded below (or empty), for independent demands, identical or not, if K and B are constant, 0 ≤ α ≤ 1, and expected costs are finite (including the expected cost of continuing), convex per period, with a minimiser in the last period.

**What changes.** Algorithms assuming one interval are not exact under i.i.d. demand. The loss is small in the three-period examples: any rule with one ordering interval loses at least 0.24% at some inventory level in the one above, and at least 0.61% and 0.76% in two others. We have no upper bound.

**Not settled.** Infinite horizon and unimodal demand: searches found no violation.

**Closest work.** The 2000 paper and its 2016 corrigendum contain neither part. The 2024 paper has the one-period case. Chan–Song (2003) and Hu and Hu (1991) could not be opened in full and could contain part 2.
