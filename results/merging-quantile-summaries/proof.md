# Setting

All items are distinct and are only compared. For a data set D and item v, rank_D(v) = #{x in D : x <= v}.
An eps-summary of D (|D| = n) must answer every query r in {1..n} with an item v such that |rank_D(v) - r| <= eps n.
A comparison-based summary can only return items it has stored, so its size is at least the number of different items it can return.

GK01 is the algorithm of Greenwald and Khanna (SIGMOD 2001, Figs. 2 and 3). Its state is n and a sorted list of tuples (v, g, Delta).
Write eps = 1/(2k), so 2 eps n = n/k.
INSERT puts (v, 1, floor(n/k)) in place, with Delta = 0 for a new minimum or maximum.
COMPRESS runs when n is a multiple of k. We run it at once, also after the last item; Fig. 3 runs it at the next arrival, see Remark 1. It scans i from right to left and deletes t_i and its descendants into t_{i+1} when
band(Delta_i) <= band(Delta_{i+1}) and g*_i + g_{i+1} + Delta_{i+1} < n/k. Here g*_i is the sum of g over t_i and its descendants.

Merging: several parties hold GK01 states of disjoint data sets D_1..D_M, all with the same eps. They are combined by any deterministic procedure in any order.
The result must be an eps-summary of the union. The procedure sees only the states.

# Theorem 1 (GK summaries are not mergeable)

Let k >= 2, c >= 3, M >= 1 be integers and delta >= 0. Put eps = 1/(2k), n = Mkc and B = ceil((2M + 1 + delta M c)/(c-1)).
There are M data sets of kc items each such that every deterministic comparison-based procedure that merges their GK01 states
(after the COMPRESS due at n = kc) into a (1+delta)eps-summary of the union must store at least floor((k-1)M/B) items.

**Corollary.** Take delta = 0 and c = 2M+2. Then B = 1, n = 2kM(M+1) = M(M+1)/eps, and at least (k-1)M items are needed.
Since (M+1)^2 > eps n, this is more than (1/(2 eps) - 1)(sqrt(eps n) - 1).
So for fixed eps = 1/(2k), k >= 2, no bound of the form O((1/eps) log(eps n)), or polylogarithmic in n, survives merging.

## Step 1: one leaf

Let x_1 < ... < x_k. The stream has c batches of k items.
- Batch 0: x_1, ..., x_k.
- Batch 1: k "junk" items, all below x_1, in increasing order (so that the scan never deletes the minimum and each leaf is itself an eps-summary; in decreasing order it need not be).
- Batch b = 2, ..., c-1: for each j one filler y_j^b with x_{j-1} < y_j^b < x_j (for j = 1: above all junk) and y_j^b < y_j^{b'} for b' < b.

**Claim.** After COMPRESS at n = kc, the tuples at or above x_1 are exactly (x_j, c-1, 0) for j = 1..k. All other tuples are junk.

Proof. In batch 0, floor(n/k) = 0, so every Delta is 0. COMPRESS at n = k needs a sum < 1, so nothing is deleted.
In batch 1 only items below x_1 arrive. COMPRESS at n = 2k needs a sum < 2, but any two adjacent tuples have g*_i + g_{i+1} >= 2, so nothing is deleted.

Induction for b >= 2: before batch b the tuples from x_1 upwards are (x_j, b-1, 0). For b = 2 this holds with g = 1.
Batch b arrives while floor(n/k) = b. No y_j^b is a new minimum or maximum, because junk lies below and x_j above. So the tuple (y_j^b, 1, b) is placed directly left of x_j.
COMPRESS now runs with n/k = b+1. Go from right to left, for j = k, ..., 1.

(i) y_j^b against x_j. Delta = 0 is in the top band, so the band condition holds.
The value Delta = b is in band 1 and the only smaller band is Delta = b+1, which is empty. So y_j^b has no descendants.
The sum is 1 + (b-1) + 0 = b < b+1, so y_j^b is deleted and x_j has g = b.

(ii) The left neighbour of x_j is now x_{j-1} (or junk if j = 1).
For j > 1 the sum is at least (b-1) + b >= b+1, so x_{j-1} stays. For j = 1 the sum is at least 1 + b, so the junk stays.

After batch b every x_j has g = b. With b = c-1 this is the claim. QED

The state does not depend on where the fillers of group j lie, as long as they are inside (x_{j-1}, x_j) and arrive in descending order.
Each group has c-2 fillers and none is stored. The true rank of x_j in its leaf is k + j(c-1).

## Step 2: two data sets with the same leaf states

Take M leaves with stored values x_{j,l}. All junk lies below every x_{1,l}, and x_{j,l} < x_{j+1,l'} for all l, l' ("cluster j" precedes cluster j+1).
The order inside a cluster is arbitrary.
Let P be a block of B consecutive elements in the sorted order of all x_{j,l} with j <= k-1.
Let u be the largest stored value below P and w the smallest stored value above P.
Because j <= k-1, w is in cluster k or earlier, and w <= x_{k,l} for every l unless w is in cluster k, where w is that cluster's smallest element. So w <= x_{k,l} for all l in every case.

For leaf l let i_l = #{j : x_{j,l} <= u} and i'_l = #{j : x_{j,l} < w}. Then sum_l (i'_l - i_l) = B, and x_{i'_l+1,l} >= w exists for every l.

- Data set D-: in each leaf, the fillers between x_{i_l,l} (or the junk) and x_{i_l+1,l} are placed above u.
  Leaf l then has exactly k + i_l(c-1) items <= u if u is an x, and at most that many if u is junk. Every stored v <= u has rank(v) <= lo := sum_l (k + i_l(c-1)).
- Data set D+: in each leaf, the fillers between x_{i'_l,l} (or the junk) and x_{i'_l+1,l} are placed below w.
  Leaf l then has k + i'_l(c-1) + (c-2) items below w. Every stored v >= w has rank(v) >= hi := sum_l (k + i'_l(c-1) + c-2) + 1.

By Step 1, D- and D+ give identical leaf states. Hence they give the same merged object and the same answer to every query. Also
  hi - lo = (c-1)B + M(c-2) + 1.

Let E = (1+delta) eps n = (1+delta)Mc/2. By the choice of B, (c-1)B >= 2M + 1 + delta M c, so hi - lo >= Mc + delta Mc + 2 = 2E + 2.
Put r = lo + floor(E) + 1. Then r - lo > E and hi - r >= 2E + 1 - floor(E) > E, and 1 <= r <= hi <= n.
An answer v <= u is wrong on D-, and an answer v >= w is wrong on D+. So the answer to query r is an element of P, and that element is stored.
There are floor((k-1)M/B) disjoint blocks, each forcing a different stored item. QED

**Remarks.**
1. Fig. 3 runs COMPRESS on the next arrival. To use the state exactly as in the paper, append one more junk item to each leaf.
   Then n = M(kc+1), both lo and hi shift by M, 2E rises by (1+delta)M/k, so B = ceil((2M+1+delta M c+(1+delta)M/k)/(c-1)), and B = 1 for delta = 0 whenever c >= 2M + 2 + M/k, for example c = 3M+2. At exactly n = Mkc without a last COMPRESS the proof gives only about half as many items (referee_report.md).
2. The bound comes from having no spare error. For delta > 0, B >= delta M, so the forced count is at most (k-1)/delta and does not grow with n.
   For example, with eps = 0.01, c = 1002 and M = 10^6, 24,512 items are forced for delta = 0 and 479 for delta = 0.1.

# Theorem 2 (the linear-size conjecture is false)

Let 1/eps be an integer. There is a deterministic comparison-based eps-summary that can be merged in any order and any tree shape, without knowing n, and has size at most
(H+1)(H+2)(H+3)/(3 eps) with H <= max(0, log2(eps n)). That is O((1/eps) log^3(eps n)) for eps n >= 2.

**Construction.** Level h = 0, 1, 2, ... holds a buffer of items of weight 2^h, with capacity k_h = (h+1)(h+2)/eps, which is even.
A single item starts in level 0. To merge, concatenate buffers level by level.
Then for h = 0, 1, ...: if buffer h has at least k_h items, sort it, take its largest even-length prefix, move every second item (the larger of each consecutive pair) to level h+1, and drop the others of the prefix.
Afterwards every buffer h has fewer than k_h items.

**Error.** Let est(v) be the total weight of stored items <= v. Total weight is preserved, so it equals n.
One compaction at level h changes the estimate at any point by 0 or -2^h, because only a pair split by that point matters.
Each compaction at level h takes at least k_h items of weight 2^h. The weight that ever moves from level h to h+1 is at most n, since weight only moves upwards.
So level h has at most n/(k_h 2^h) compactions over the whole merge tree, and
 0 <= rank(v) - est(v) <= sum_h n/k_h = eps n sum_h 1/((h+1)(h+2)) <= eps n.

**Query r.** Return the smallest stored v with est(v) >= r. It exists because the total weight is n. Then rank(v) >= est(v) >= r.
Just below v the estimate is at most r-1, so at most r-1+eps n items are smaller than v, and rank(v) <= r + eps n.

**Size.** If level h >= 1 is not empty, then 2^{h-1} k_{h-1} <= n, so 2^{h-1} h(h+1) <= eps n and hence 2^h <= eps n.
With H the highest non-empty level, the size is below sum_{h<=H} k_h = (H+1)(H+2)(H+3)/(3 eps). QED

**Remark.** This is the usual compactor argument (Manku-Rajagopalan-Lindsay 1998; Karnin-Lang-Liberty 2016; Karnin-Liberty 2019, which give deterministic arbitrary merging when a bound on n is known) with capacities whose reciprocals are summable from the bottom level up. That choice removes the need to know n.
Any a_h with sum 1/a_h <= 1 may replace (h+1)(h+2). With a_h proportional to (h+1) log^2(h+2) the size is O((1/eps) log^2(eps n) (log log(eps n))^2).
