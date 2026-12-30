# Candidate proof of the forest price bound

**Historical draft · 30 December 2026.** Cross-family review was pending at the time of this snapshot. See the [newer proof](https://github.com/dsanimm/autonomous-applied-research/blob/1cd0aa2212990f5348d1269cc23641659186a423/reports/robust-panels/proof.md) for the reviewed argument and its limits. The [report](https://github.com/dsanimm/autonomous-applied-research/blob/1cd0aa2212990f5348d1269cc23641659186a423/reports/robust-panels/README.md) describes the review scope. The report remains provisional and unscored. Priority is unresolved.

## What must be read

For the stipulated outward-directed linear Gaussian tree, every possible root can produce the known observational law. To move the root across one incident edge, write the marginal density at the old root times the conditional density at its child in the opposite order. This refactors the same bivariate Gaussian without changing any other factor. The new conditional variance is positive, and the covariance is nonzero. Sampling down the resulting tree with independent Gaussian residuals gives a structural model with the same law. Repeating the move reaches every vertex.

For an edge directed from $u$ to $v$, the coefficient is the known observational slope $\mathrm{Cov}(X_u,X_v)/\mathrm{Var}(X_u)$. All edge slopes are nonzero in either possible direction. In a query from $s$ to $t$, if the first edge points into $s$, the unique path cannot carry a directed effect. Otherwise it starts toward a child and remains outward, so the effect is the product of the known slopes on that path. Reading a neighbor after randomizing $u$ returns its observational slope on $u$ if it is a child, and zero for a parent since the new input is independent of the parent.

Let $F$ contain the distinct first edges of the requested paths. Write $a_i$ for the number of blocks reading edge $i$ at either endpoint. For each hypothesized root, form the sequence of predicted vectors on the fixed schedule. Hamming distance counts positions with different vectors, regardless of how many coordinates differ at a position.

Two roots reverse exactly the edges of the path joining them. If their query answers differ, they disagree on a first edge $i\in F$, so every block reading $i$ differs. Conversely, using the two endpoints of any $i\in F$ as roots reverses only $i$. At least one requested answer changes, and the distance is exactly $a_i$. For nonempty $F$ the minimum distance over pairs **with different answers** is therefore $\min_{i\in F}a_i$.

With $t$ corrupted blocks and $e$ known erasures allowed, distance at least $d=2t+e+1$ leaves more than $2t$ differences after erasures. Enumerate the roots within $t$ mismatches of the available data. The true root is among them and all candidates agree on the answers. Conversely, at distance below $d$ erase up to $e$ differing positions, leaving at most $2t$. Partition the remaining differences into two sets of size at most $t$. Copy one root’s predictions on one set and the other root’s on the other set. This transcript is admissible for either answer. With no required edges there is nothing to recover.

## Exact pricing by endpoint splits

Delete unnecessary readings so each required edge has exactly $d$. Split its integer demand between its two endpoints, allowing either share to be zero. At vertex $u$ let $\ell_u$ be the sum of its shares and $p_u$ their maximum, zero if there are none. Write $b_u$ for its width and $c_u>0$ for its price per block. The proposed optimum is

$$
C_d=\min_{\text{splits}}\sum_u c_u\max\left(p_u,\left\lceil\frac{\ell_u}{b_u}\right\rceil\right).
$$

A block cannot read an edge twice or read more than $b_u$ neighbors. For the converse, concatenate the assigned readings grouped by edge. Deal them cyclically into the indicated number of blocks, skipping zero loads. A group never revisits a block and the block sizes differ by at most one. Hence both constraints hold.

One can minimize on each component separately. Root it arbitrarily. For each possible share of the parent edge at $u$, initialize a state with that load and peak, at zero accumulated child price. Process one child at a time, trying each local share $x=0,\ldots,d$ and adding the optimal child price for share $d-x$ at that child. Update the load by $x$ and the peak by taking the maximum with $x$. Retain only the least price at each new load and peak. After all children, add the local charge and minimize. At a root use initial load zero. Subtrees couple to the parent only through one split, proving the recursion by induction. The state counts and operation count are polynomial in the number of vertices and $d$, potentially pseudopolynomial in binary-encoded fault budgets.

## The price bound

Assume $F$ is a nonempty forest. For uniform width one can take $B=b$. For varying widths, cap each at its degree in $F$, ignore isolated vertices and take $B$ to be the largest resulting width. The cap does not change legal panels. The argument only needs every local width $b$ to satisfy $1\le b\le B$.

Set $q=\lceil d/B\rceil$ and $L=d+q$. We propose

$$
\frac{L}{2}C_1\le C_d\le dC_1.
$$

Repetition gives the upper bound. For $d=1$ the two bounds agree, and for $B=1$ every reading is separate, so each edge uses its cheaper endpoint $d$ times. Assume henceforth $B,d\ge2$ and put $g=d-q\ge1$.

The strategy is to rearrange **four copies** of a demand-$d$ design into **$2L$ single covers** without increasing the total price. Call the single covers layers. Take an optimal design and discard surplus readings. At one vertex let $y$ be its block count, $b$ its local width and $x_i$ its readings of incident edge $i$. Then

$$0\le x_i\le\min(d,y),\qquad \sum_i x_i\le by.$$

Define

$$A(x)=\min\{2x,\max\{L/2,2x-g\}\}.$$

This is $L/2$ clipped to $[2x-g,2x]$. Reflection about $L/2$ maps that interval to the corresponding interval for $d-x$ because $L+g=2d$. Consequently $A(x)+A(d-x)=L$. Also $0\le A(x)\le L$ and $2A(x)$ is an integer.

At each vertex allocate $4y$ blocks across the $2L$ layers, permitting unused slots. Assign edge $i$ to this endpoint in exactly $2A(x_i)$ distinct layers. The next section proves local feasibility.

To join the local assignments, root each component. Proceed from parent to child. Permute all layer labels at the child so that its layers for the shared edge are the complement of those at its parent. The cardinalities match by reflection. A child has only one previously treated edge, so this operation preserves every earlier agreement. It also preserves the local capacities. Thus every layer reads every edge exactly once. Discard empty blocks. Each layer costs at least $C_1$, and the total costs at most $4C_d$. Dividing $2L C_1\le4C_d$ by four yields the proposed lower bound. This permutation step needs the forest property.

## Local assignment by flow

Write $2y=mL+h$, $0\le h<L$. Give $2h$ layers $m+1$ blocks each and the other $2(L-h)$ layers $m$ blocks each. This uses $4y$ blocks. Build a flow network with source arcs of capacity $2A(x_i)$ to edge nodes, unit arcs from each edge node to every layer node, and sink arcs of capacity $b$ times the layer’s block count. An integral flow saturating all source arcs supplies the assignment. Within a layer the edges are distinct, so partitioning them among its blocks is immediate.

For a cut with edge nodes $S$ on the source side and $s=|S|$, the other edge nodes cost their source capacities. Each layer contributes at least the smaller of $s$ and its sink capacity, attained by choosing its cheaper side. The integral max-flow min-cut theorem therefore reduces feasibility, after dividing by two, to

$$
\sum_{i\in S} A(x_i)
\le (L-h)\min(s,bm)+h\min(s,b(m+1)).
$$

If $s\le bm$, use $A\le L$. If $s\ge b(m+1)$, use $\sum A\le2by$. For $m=0$ and $s<b$, use $A(x_i)\le2y=h$. If $b=1$ no intermediate integer size remains.

### Intermediate subset sizes

Let $m\ge1$ and $s=mb+t$ with $1\le t<b$, where $t$ here denotes the excess subset size. The desired upper bound becomes $mbL+th$. Let $k$ count the edges of $S$ having $A>L/2$. For these, $A=2x-g$. For the others use either $A\le L/2$ or $A\le2x$. This gives two bounds on the same sum,

$$
\frac{(s+k)L}{2},\qquad 2by-kg=mbL+bh-kg.
$$

Both cases below use $bq\le d+b-1$, since $q=\lceil d/B\rceil\le\lceil d/b\rceil$. In particular

$$
(b+1)g\ge(b-1)(L-2),\qquad bg\ge(b-1)(d-1).
$$

**Case 1.** If $h\ge L/2$ and $k\le mb$, the first bound is at most $mbL+tL/2\le mbL+th$. Otherwise within this case $k\ge mb+1$. For $m=1$, $2y=L+h$ is even and below $2L$, so $h\le L-2$. Hence $kg\ge(b+1)g\ge(b-1)h$. For $m\ge2$, use $kg\ge(b+1)g+bg$ and $bg\ge b-1$ to get $kg\ge(b-1)(L-1)\ge(b-1)h$. In both subcases $kg\ge(b-t)h$, as needed for the second bound.

**Case 2.** If $h<L/2$ and $k\le mb-t$, the first bound is at most $mbL$. Otherwise $k\ge mb-t+1\ge b-t+1$. Since $h<L/2<d$, the integer $h$ is at most $d-1$. Thus

$$
kg\ge(b-t+1)g
\ge\frac{(b-t+1)(b-1)}{b}(d-1)
\ge(b-t)h.
$$

The last step uses $(b-t+1)(b-1)-b(b-t)=t-1\ge0$. Again the second bound suffices. This covers every cut with the common choice of $q$, even when widths differ.

The [sharp stars and the counterexample on four vertices](README.md#proposed-sharp-price-bound) identify the claimed range of the argument. The [finite checks](panel_bounds.py) are supporting examples only.
