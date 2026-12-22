**Claim.** Store k ≥ 2 copies of each item on k different nodes, with load proportional to node capacity, except that no node holds more than one copy of an item: a node whose share would exceed that holds one copy of everything and the rest is shared in proportion. After a node loss, restoring proportional load requires at least re-creating the lost copies. A published evaluation treats that volume as the best possible cost. No placement method can always reach it.

- **Smallest case:** capacities 2,1,1,1, k=2. For every proportional placement, extra movement averaged over the three small-node losses is at least 1/6 of the lost copies.
- **General gap:** with k−1 nodes of capacity m−1 and m ≥ 3 of capacity 1, the least average cost over small-node losses is exactly 1+(k−1)(m−2)/(km) times the volume, approaching 2−1/k.
- **One odd node:** with n ≥ k+2 nodes, one of relative size r, extra movement is unavoidable exactly when r\* < r < (n−1)/(k−1), where r\* = [√((n−2)²+4(n−1)(n−2)/(k−1)) − (n−2)]/2. Five racks, k=3: 1.372 < r < 2.

**Evidence.** Proof; exact-arithmetic constructions and linear programs agree on small cases.

**Limits.** The placement is fixed before the lost node is known. Exact proportionality matters: for 2,1,1,1, allowing 5.3% overload removes the extra movement. Our sufficient condition triggered on none of six held-out public Ceph node sets (k=2, 3).

**Closest work.** SPREAD (SODA 2008) proves O(1)-competitive movement, using the volume only as a lower bound. Miranda et al. (2011) normalise measurements to it. Ceph's crush-lean (2026) proves proportional placements exist for a fixed node set. We found no result on whether the volume is attainable; the original Redundant Share paper was inaccessible.
