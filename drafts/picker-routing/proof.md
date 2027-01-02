# Proofs

## Model
Aisles i = 1..m, cross-aisles (rows) r = 0..n, so n blocks. Vertex (i,r) is an intersection. Subaisle [i,r] joins (i,r-1) to (i,r) and has length L_r > 0, the same for all aisles. Aisles i and i+1 are w_i > 0 apart in every row. Picks lie strictly inside subaisles; the depot is either such a point or an intersection. A *tour subgraph* T is a multiset of edges of the graph (subaisles cut at picks) that is connected, has even degree everywhere and contains all picks and the depot; its length is the minimum walking distance it represents (Ratliff-Rosenthal). At least two aisles are non-empty (contain a pick or the depot), so T has a horizontal edge.

If an edge has multiplicity 3 or more, removing two copies keeps T a tour subgraph and shortens it. In a subaisle, all segments have the same parity (picks have even degree). So a minimum T has each subaisle either **single** (each segment once), **double** (each segment twice), or **partial** (segments 0 or 2, at least one 0). *Double* is always meant for the full subaisle.

g[i,r] = largest distance between consecutive points among the two ends and the picks (and interior depot) of [i,r]. An empty subaisle has g = L_r; a subaisle with n_p such points has g >= L_r/(n_p+1).

"Connected" below ignores vertices with no edges, unless they must be visited.

## Lemma 1 (replacement)
Let T be any tour subgraph with [i,r] double and [j,r] single, where j = i+1 or i-1 and the spacing is w. Then there is a tour subgraph T" with the same multiplicities except that [i,r] becomes partial and at most one horizontal edge between aisles i and j in row r-1 or r gains two copies. Its length is at most |T| + 2(w - g[i,r]).

*Proof.* Delete both copies of a longest pick-free segment of [i,r]. Degrees stay even, every pick is still attached to one end of [i,r], and the length falls by 2g. If the result is connected, stop. Otherwise it has exactly two components, one containing x = (i,r-1), the other y = (i,r). The vertices x' = (j,r-1) and y' = (j,r) are joined by the single subaisle [j,r], so they lie in one component. If that is the component of x, add two copies of the edge y y'; if it is that of y, add two copies of x x'. This joins the components, keeps degrees even and costs 2w. The edge had no copies before, since its ends were in different components. QED

## Lemma 2 (sliding)
Among minimum tour subgraphs let T have the fewest double subaisles, and let [i,r] be double in T. Then for some adjacent aisle j, [j,r] is single in T, and there is another minimum tour subgraph T', also with the fewest doubles, in which [j,r] is double and [i,r] is single.

*Proof.* From [i,r] walk up aisle i: stop successfully at the first vertex with a horizontal edge; if a vertex has none, continue if the next subaisle up is double and otherwise stop unsuccessfully. Do the same downwards. Suppose both walks are unsuccessful. At each of the two stopping vertices there is no horizontal edge, and one double subaisle is incident, so by parity the next subaisle beyond (if any) is not single; it is partial. Then the chain with its partial ends is a whole component of T without horizontal edges, a contradiction.

So there is a chain of consecutive double subaisles D_1 = [i,r], ..., D_k in aisle i, from u (the far end of D_1) to v, where v has a horizontal edge e to some adjacent aisle j, and no vertex strictly between u and v has a horizontal edge. Write u', v' for the vertices of aisle j in the rows of u and v. Make T' as follows: remove one copy of e = v v' and one copy of every D_t; add one copy of u u' and one copy of each subaisle of aisle j facing D_1..D_k.

*Degrees.* u: -1+1. v: -1-1. Inner vertices of the chain in aisle i: -2. u': +1+1. v': -1+1. Inner vertices in aisle j: +2. All stay even. *Connectivity.* T' contains the path v', ..., u', u, ..., v through aisle j, u u', and the remaining copies in aisle i. So the ends of each removed edge remain connected and the added edges are attached. *Coverage.* Aisle i keeps one copy everywhere on the chain.
*Length.* Unchanged: -w+w and -L+L for every t. Now normalise: in aisle j, a previously partial subaisle now has all segments at 1 or 3; reduce to 1. A previously double one has 3; reduce to 1. A previously single one is now double. If u u' has 3 copies, reduce to 1. Reductions never lengthen, keep parity, keep an edge present and so keep connectivity.

T' is a tour subgraph of length at most |T|, hence minimum. Its number of doubles is that of T, minus k, minus the number of facing subaisles that were double, plus the number that were single. Since T has the fewest, all k facing subaisles were single. In particular [j,r] was single in T, and in T' it is double while [i,r] is single; the counts are equal. QED

## Theorem 1
Let T be a minimum tour subgraph with the fewest doubles. Then:

(a) every double [i,r] of T has an adjacent aisle j, at spacing w, with **g[i,r] < w and g[j,r] < w**, [j,r] being single in T;
(b) no double is in the first or last block;
(c) at least two subaisles of block r, in aisles other than i, are single. So m >= 3.

Hence deleting the double option from every subaisle that is in an outer block, or has no adjacent aisle satisfying (a), never changes the optimal length.

*Proof of (a).* Take j and T' from Lemma 2. If g[i,r] >= w, Lemma 1 applied to T gives a tour subgraph no longer than T with one double fewer. If g[j,r] >= w, Lemma 1 applied to T' (where [j,r] is double and [i,r] single) gives the same contradiction.

*Proof of (c).* The edges crossing between rows r-1 and r form a cut, and a cut of an even multigraph is even. Doubles contribute 2 and partial subaisles contribute 0 once cut at a missing segment. So the number of singles in block r is even; by (a) it is at least 1, so at least 2. All are in aisles other than i.

*Proof of (b)* (Dunn et al., arXiv:2512.08235, proved that some minimum tour has no outer-block doubles; here it is needed for the same T.) By symmetry take r = 1; let u_i = (i,0). Call T *extremal* if it is minimum with the fewest doubles.

 Claim 1. If T is extremal, [i,1] is double and u_i has a horizontal edge, then u_i has exactly one to each side. Indeed suppose there is one to side j. The chain from [i,1] to v = u_i has just k = 1 subaisle, so the proof of Lemma 2 applies with this e: [j,1] is single. Degree at u_i is 2 plus its horizontal copies, so these number 2 or 4 in total with at most 2 per side. If side j has 2 copies, then T' of Lemma 2 still has one copy of e = u_i u_j, and has u u' in row 1, [i,1] single and [j,1] double. So u_j and (j,1) are joined by a path through aisle i, and deleting both copies of a longest pick-free segment of [j,1] leaves a strictly shorter tour subgraph, a contradiction. So each side has 0 or 1 copies, and an even positive total gives 1 and 1.

 Claim 2. If T is extremal, [i,1] is double and u_i has no horizontal edge, then u_i is the depot. Otherwise delete both copies of the segment from u_i to the next point of the subaisle; only u_i is lost, and the tour is shorter.

 Suppose T is extremal, [i,1] is double and u_i has horizontal edges. By Claim 1 it has one to each side, so aisles i-1 and i+1 exist, and T can be slid to either side j. In T', u_j has lost its single edge to u_i. By Claim 1 applied to T', u_j must have either one edge to each side, which is false as it has none towards i, or no horizontal edge. So by Claim 2, u_j is the depot. This holds for j = i-1 and j = i+1, a contradiction.
 Suppose T is extremal, [i,1] is double and u_i has no horizontal edge. By Claim 2, u_i is the depot. Slide as in Lemma 2. The chain leads from u_i downwards, so u = u_i, and T' is extremal with [j,1] double and the horizontal edge u_i u_j present. This is the case just excluded. QED

## Corollaries
0. *Several candidate positions per article.* Adding points to a subaisle never increases g. Compute g for every subaisle with all positions that might be visited, and the depot, present. Suppose that for each aisle j next to aisle i, at its own spacing w, at least one of g[i,r] and g[j,r] is >= w. Then no neighbour satisfies Theorem 1(a), and the double of [i,r] can be dropped whichever positions are chosen, as long as at least two aisles are in use. One neighbour that fails the test is not enough when there are two.
1. *Empty subaisles.* If L_r >= w for all spacings, an empty subaisle never needs a double. More generally, if a double in block r is needed, some neighbour at spacing w satisfies Theorem 1(a). Then both of these subaisles of an interior block have n_p + 1 > L_r/w, that is at least floor(L_r/w) points to visit strictly inside, where a depot inside the subaisle counts as one.
2. *Price of forbidding doubles.* Applying Lemma 1 to the doubles of T one after another (the single neighbour of each double is never altered) gives a tour subgraph without doubles of length at most OPT + sum over doubles of 2(w - g[i,r]), with w the spacing to the neighbour used.

## Theorem 2 (the gap condition cannot be weakened)
Take 3 aisles 0, 1, 2 at spacing w and 3 blocks of lengths A, L, B. In the middle block let aisle k hold any finite pick set Q_k (possibly empty) with largest gap g_k, and let G = max g_k. Fix h, e > 0 with e <= A/2, e <= B/2, h < A. In block 1, aisles 0 and 2 hold non-empty pick sets with largest gap at most h, and aisle 1 holds one pick at distance e above row 1. In block 3, aisles 0 and 2 each hold one pick at distance e below row 2, and aisle 1 is empty. The depot is any one of the picks. Put

 mu = min(A - 2h - e, A - 2e, B - 2e), and S = 4w + 2A + 4L + 6e.

If G < w and G < mu, then every minimum tour subgraph has a double in the middle block, the optimum is S, and every tour subgraph without a double in the middle block has length at least S + 2(min(w, mu) - G). If mu >= w, the shortest tour subgraph without any double has length exactly S + 2(w - G).

*Upper bounds.* Let T* have: single edges along rows 0 and 2 over both gaps (4w); aisles 0 and 2 single in blocks 1 and 2 (2A + 2L); [1,2] double (2L); two copies from (1,1) up to the pick of aisle 1 in block 1 (2e); two copies from (0,2) and from (2,2) down to the picks in block 3 (4e). Degrees are even, T* is connected, all picks are covered, and its length is S. Using row 1 in place of row 2 between aisles 0 and 1 gives another tour subgraph of length S, with [0,2] double and [1,2] single; likewise for aisle 2. Choose the version whose double is in an aisle with g_k = G. An adjacent middle subaisle is single, so Lemma 1 gives a tour subgraph without doubles of length at most S + 2(w - G).

*Costs of any tour subgraph T.* Assume multiplicities at most 2 (reducing 3 or 4 by two keeps T a tour subgraph, does not lengthen it, and does not change which subaisles are single, double or partial, if a subaisle with all multiplicities even and positive is called double). Let a, c, b be the costs in blocks 1, 2, 3. As in Theorem 1(c), each block has an even number of singles, so 0 or 2.

 (H) The edges between two adjacent aisles form a cut with picks on both sides, so their number is even and at least 2. Horizontal edges therefore cost exactly 4w or at least 6w.

 (B3) If block 3 has a single or a double, b >= 2B >= 4e + 2mu. Otherwise all its subaisles are partial. Then rows 2 and 3 are not joined in block 3; T is connected and has picks above row 2, so T avoids row 3, the two picks hang from (0,2) and (2,2), and b >= 4e.

 (B1) Call block 1 *standard* if aisles 0 and 2 are single and aisle 1 is partial with its pick hanging from (1,1). Then a >= 2A + 2e. In all other cases a >= 2A + 2e + 2mu:
  - aisles 0 and 2 single, aisle 1 partial, its pick hanging from row 0: a >= 2A + 2(A - e) = 2A + 2e + 2(A - 2e);
  - aisles 0 and 2 single, aisle 1 double: a = 4A;
  - aisle 1 and one of aisles 0, 2 single: the third costs at least 2(A - h), so a >= 4A - 2h;
  - no singles: each of aisles 0 and 2 is partial or double and costs at least 2(A - h), so a >= 4A - 4h = 2A + 2e + 2(A - 2h - e).
  The second and third values are at least 4A - 4h too.

 (B2) T has picks in blocks 1 and 3 and is connected, so the middle block has a single or a double. If it has no double, it has exactly two singles, and the third subaisle k is partial, which leaves out at most one pick-free segment: c >= 2L + 2(L - g_k) >= 4L - 2G.

*T without a middle double.* If block 1 is not standard or block 3 is not all partial, then |T| >= 4w + (2A + 2e) + 4e + 2mu + 4L - 2G = S + 2(mu - G).
 Otherwise block 1 is standard and block 3 is all partial, so row 3 is not used. I show that horizontal edges cost at least 6w; then |T| >= S + 2(w - G). Suppose they cost 4w, so each gap between aisles has exactly two copies. Vertex (0,0) has one vertical edge, so gap 0-1 has exactly one copy in row 0; the other is in row x, x = 1 or 2. Likewise gap 1-2 has one copy in row 0 and one in row y, y = 1 or 2. If x = 1, then (0,1) has one vertical edge above it and one horizontal edge, so [0,2] is not single, hence partial. Then (0,2), which is in T because a pick hangs from it, has no horizontal edge and no link upwards to (0,1): T is disconnected, a contradiction. So x = 2 and, by symmetry, y = 2. Now (0,1) and (2,1) have no horizontal edge and one vertical edge above, so [0,2] and [2,2] are single and [1,2] is partial. Vertex (1,1) is in T, has no horizontal edge, and the subaisles above and below it are partial: T is disconnected, a contradiction.

 So every T without a middle double has |T| >= S + 2(min(w, mu) - G) > S >= OPT. Every minimum tour subgraph has a middle double.

*The optimum is S.* By Theorem 1 some minimum T has the fewest doubles and none in blocks 1 and 3. It has a middle double, and by Theorem 1(c) the other two middle subaisles are single, so c = 4L. With (H), (B1), (B3): |T| >= 4w + 2A + 2e + 4e + 4L = S. QED

## Corollary 3 (equal blocks)
Let all three blocks have length L and let Q, Q' be non-empty pick sets for two adjacent subaisles of the middle block, with largest gaps below w. Then there are picks for the rest of a 3-aisle, 3-block warehouse such that every minimum tour has a double in the middle block. *Proof.* Put a copy of Q in the third aisle. Since Q, Q' are non-empty, G < L; choose h and e with 2h + e < L - G and 2e < L - G, so mu > G. QED
Together with Theorem 1(a) the condition "both largest gaps are below the aisle spacing" is exactly what the picks of two adjacent subaisles must satisfy for the pair to be able to play this part.

## Corollary 4 (size of the saving)
In Theorem 2 with G < w and equal blocks of length L >= w + max(2h + e, 2e), which gives mu >= w, forbidding doubles lengthens the optimum by the factor 1 + 2(w - G)/(4w + 6L + 6e). For G, h, e -> 0 and L -> w this tends to 6/5; for L = 2w it tends to 9/8. (Instances near the limit have very many picks.) I do not claim that 6/5 is the worst case.
