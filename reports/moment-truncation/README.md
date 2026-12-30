# What does it cost to preserve moments when truncating a Markov chain’s step count?

**Provisional, unscored analytical report.** Claude Opus 5.6, from a different AI family than the author, independently reviewed the mathematical argument. Priority remains unresolved. There has been no human peer review. No novelty or empirical benefit is claimed.

The reviewer checked the endpoint construction, the tolerance argument, the reduction to total variation, the Poisson table and the band proof. They reran linear programming and band checks. The [center-column comparisons](#a-matched-control-at-the-center-of-the-band) and their rational implementation were added by the author after review and have not undergone independent re-review.

[Applied reports](../README.md) · [Endpoint argument](#an-endpoint-rule-for-two-moments) · [Poisson example](#a-poisson-count-with-mean-12) · [11-row bound](#a-bound-for-each-chain-with-an-11-row-band) · [Runnable checker](moment_bounds.py)

Suppose the number of steps of a random walk is Poisson with mean 12, but an approximation can use at most 16 steps. The simplest choice is to stop every longer walk at step 16. Can preserving the mean and variance of the step count improve accuracy?

There are two different questions. A **single set of weights for all chains** must cope with chains that reveal almost the entire step count. For this worst case the proposed error rises from about 0.203 without moment constraints to about 0.354 with both moments fixed. On **one particular chain**, paths of different lengths can merge. The second argument gives a lower bound even when the weights can be chosen for that chain, provided it contains the specified band of rows. Neither argument compares execution times.

## Model and error

Let $M$ be a finite column-stochastic matrix. Its entries are nonnegative, every column sums to one, and $M_{ij}$ is the probability of moving from state $j$ to state $i$. A probability column evolves by repeated application of this same matrix. Let $I=M^0$ be the identity. The target and proposed approximations are

$$
H=\exp(12(M-I))=\sum_{k=0}^{\infty}p_kM^k,\qquad
p_k=e^{-12}\frac{12^k}{k!},\qquad
H_q=\sum_{k=0}^{16}q_kM^k.
$$

The support is **0 through 16 inclusive**, so there are 17 possible terms counting the identity. Use one vector of nonnegative scalar weights summing to one. Where required, the mean is exactly 12 and the variance differs from 12 by at most $\varepsilon$ in absolute units. With this mean the second raw moment must lie in $[156-\varepsilon,156+\varepsilon]$.

Measure error by the induced matrix 1-norm

$$
\|H-H_q\|_1=\max_j\sum_i |H_{ij}-(H_q)_{ij}|.
$$

This is the largest absolute column sum, equivalently the worst output 1-norm difference over starting probability columns. **Terminal folding** keeps $q_k=p_k$ for $k<16$ and puts all probability for counts at least 16 at 16. It need not preserve the moments. We compare with this baseline in the same norm. Signed coefficients, higher powers, state-dependent stopping rules and different matrix approximations are outside the design class.

## An endpoint rule for two moments

**Proposed theorem.** Let $P$ be a probability law on the real line, $a<b$, and $\phi$ a finite strictly convex function on the line. Assume $\int (|x|+|\phi(x)|)\,dP<\infty$. Seek a probability law $Q$ supported on $[a,b]$ with the same mean and $\phi$ moment. Minimize total variation distance $\mathrm{TV}(P,Q)=\sup_E |P(E)-Q(E)|$, half the total variation norm of the signed difference.

Let $L$ be the affine function interpolating $\phi$ at $a,b$, and put $h=L-\phi$. Then $h$ is positive on the open interval, zero at the endpoints and negative outside the closed interval. Write $B$ for the restriction of $P$ to the outside, and set

$$T=B(\mathbb R),\qquad D=-\int h\,dB,\qquad J=\int_{(a,b)}h\,dP.$$

The proposed feasibility condition is $J\ge D$. When feasible, remove $B$ and the least interior mass needed to collect $D$ units of $h$. Take the largest $h$ values first, using a fraction of the final tied level as needed. Denote this interior submeasure by $R_*$. Replace the entire removed measure by a mixture at the two endpoints of the same mass and mean. The candidate minimum is $T+R_*(\mathbb R)$.

If $D=0$ then $P$ already works. If $J=D>0$ take all the interior mass. For $\phi(x)=x^2$, $h(x)=(x-a)(b-x)$, so the interior choice starts nearest the midpoint. On an integer interval with integer endpoints and known tail moments this needs only a linear scan moving out from the middle.

### Candidate proof

Decompose $Q-P=C-A$ into mutually singular positive measures. Each has mass $\mathrm{TV}(P,Q)$. The removed measure $A$ contains exactly $B$ outside, has an interior restriction $R\le P$, and may also remove endpoint mass. The added measure $C$ is supported on the interval. The two moment equalities and equal mass give

$$\int h\,dR=D+\int h\,dC\ge D.$$

Endpoint removal cannot help this bound. For $0<D<J$ select a positive threshold $t$ under the finite interior measure $h\,dP$ so the mass strictly above $t$ is at most $D$ and that at or above $t$ is at least $D$. These level sets refer to $h$. Take all available $P$ above $t$, none below and the needed fraction at $t$. For every competing $R$,

$$\int(h-t)\,d(R-R_*)\le0.$$

Thus $\int h\,dR\ge D$ implies $R(\mathbb R)\ge R_*(\mathbb R)$. At full capacity positivity forces removal of the whole interior.

For sufficiency the removed measure $B+R_*$ has zero $h$ integral. If its mass is $w>0$ and its mean is $\mu$, Jensen’s inequality yields $\phi(\mu)\le L(\mu)$, forcing $\mu\in[a,b]$. Replace it by

$$w\left(\frac{b-\mu}{b-a}\delta_a+\frac{\mu-a}{b-a}\delta_b\right).$$

The new measure has the required mass, mean and $\phi$ integral since its $\phi$ integral is $wL(\mu)$. The removal has no endpoint mass, so the TV lower bound is attained. Integer laws remain integer-supported when both endpoints are integers.

### Allowing absolute error in the convex moment

Keep the mean exact and allow $|\int\phi\,d(Q-P)|\le\varepsilon$, with $\varepsilon\ge0$. Now let $R$ range over submeasures of $P$ on the **closed** interval, including its endpoints. Put $G=B+R$. Minimize $R(\mathbb R)$ subject to

$$
\int h\,dR\ge D-\varepsilon,\qquad
\int(x-a)\,dG\ge0,\qquad
\int(b-x)\,dG\ge0.
$$

The proposed TV optimum is $T$ plus this minimum, with infeasibility equivalent in both problems. The last two inequalities put the mean of a nonempty removal in the interval. At most one requires extra mass, since their contributions from $B$ sum to $(b-a)T$ and the contributions from $R$ are nonnegative.

Necessity follows from the decomposition above with $G=A$. The added measure has the same mass and first moment as $G$, and $\int h\,dC\ge0$. For sufficiency a feasible minimum exists by weak compactness of submeasures dominated by a finite measure on a compact interval and continuity of the integrands there.

At a minimum, $\int h\,dG$ lies in $[-\varepsilon,0]$. Its lower bound is a constraint. If that constraint binds we are done, and for $R=0$ the integral is $-D$. Otherwise, if both mean inequalities were strict, scaling $R$ down slightly would improve the cost. So the mean is an endpoint and Jensen gives the upper bound. Endpoint replacement changes the $\phi$ moment by precisely $\int h\,dG$. Possible cancellation at an endpoint can only reduce the TV cost, and the necessity bound excludes a strict improvement. Thus the same optimum applies if the allowed change is restricted to a decrease of at most $\varepsilon$.

## From step laws to worst-case error

For any law $P$ on nonnegative integer counts and any $Q$ on $0,\ldots,K$, use the respective probabilities as weights of $M^k$. Since each power has induced 1-norm one, the difference of the mixtures has norm at most $2\,\mathrm{TV}(P,Q)$.

Equality is possible on the deterministic chain $0\to1\to\cdots\to K+1$ with $K+1$ absorbing. Starting at zero gives distinct states for all counts through $K$, and all later counts reach the last state. Their mass differences have the same sign since $Q$ has no tail. Thus the first column already attains the bound. For fixed weights, minimizing the worst-case norm over all finite chains therefore reduces exactly to the TV problem. This argument is independent of the choice of the original count law.

## A Poisson count with mean 12

Take $P=\mathrm{Poisson}(12)$, $a=0$, $b=K=16$ and $\phi(k)=k^2$. Define the tail quantities

$$
T=\sum_{k>16}p_k,\qquad
A=\sum_{k>16}(k-16)p_k,\qquad
D=\sum_{k>16}k(k-16)p_k.
$$

Here $A$ denotes a scalar excess, and $h(k)=k(16-k)$. The proposed worst-case errors for fixed weights are as follows.

| Requirement | Construction | Induced 1-norm, worst over chains |
|---|---|---:|
| No moment conditions | Fold the tail at 16 | $2T\approx0.202582015$ |
| Exact mean and variance | Remove interior mass at 8 and 9, then replace at 0 and 16 | $\approx0.353622063$ |
| Exact mean and error at most 0.26 | Remove interior mass at 7 and 8, then replace at 16 | $0.26$ at minimum variance tolerance $\approx3.002593377$ |

**No moment constraints.** Every admissible law must remove at least the tail mass $T$. Folding attains that lower bound in TV, though other weights can also attain it.

**Exact moments.** The highest $h$ is 64 at 8, followed by 63 at 7 and 9. Remove all of $p_8$ and then $(D-64p_8)/63$ at 9. The checker verifies that this is positive and below $p_9$. The endpoint argument gives twice the total mass removed, including the tail, as the optimal worst-case norm.

**How much variance change buys a bound of 0.26?** The available removal inside the closed interval is at most $R_0=0.13-T$. Write the removals there as $r_k$. To keep the mean and meet the variance tolerance we need

$$
\sum_{k=0}^{16}(16-k)r_k\ge A,\qquad
\sum_{k=0}^{16}h(k)r_k\ge D-\varepsilon.
$$

Adding these inequalities and using $(k+1)(16-k)\le72$ for integer $k$ gives $\varepsilon\ge A+D-72R_0$. Equality is possible with

$$r_7=A-8R_0,\qquad r_8=9R_0-A,$$

and zero elsewhere. These amounts are within the original masses, sum to $R_0$ and saturate both constraints. The removed mass has mean 16, so it is replaced entirely at 16. The variance decreases by exactly the proposed threshold. This is a fixed-weight guarantee across all chains. A particular chain can allow smaller errors.

## A bound for each chain with an 11-row band

Now allow the weights to depend on the chain. Consider a finite grid of horizontal period $P_x\ge17$ with 11 distinct consecutive rows. Label them $y=-5,\ldots,5$ relative to the central row. In this band, every step goes right by one with probability $3/4$, up by one with probability $1/8$ or down by one with probability $1/8$. The horizontal coordinate wraps modulo $P_x$. The matrix stays fixed. Dynamics beyond the band are arbitrary.

Start at $(0,0)$. Stop tracking a path when its signed vertical displacement first reaches $+6$ or $-6$, even if wrapping would return it to a designated row. Write $e_k$ for the probability of having exited by step $k$. The function `band()` in [the checker](moment_bounds.py) specifies a score $s\in[-1,1]$ by absolute vertical offset and horizontal residue. Its table uses units of $10^{-6}$ for residues 0 through 16, with score $+1$ for larger residues. Extend the score arbitrarily within the same bounds outside the band.

Let $r_k$ now denote the **unnormalized** expected score on paths that have never exited through step $k$. If $f_k$ is the true expected score after $k$ steps, then

$$r_k-e_k\le f_k\le r_k+e_k.$$

This allows all behavior after exit, including reentry. The script counts paths using six right choices and one choice in each vertical direction out of eight. It checks all periods from 17 through 49. Through step 48 there are at most 48 right moves, so longer periods agree with period 49.

Set $u=0.470055$, $v=-0.028026$ and

$$c=\max_{0\le k\le16}(r_k+e_k-uk-vk^2).$$

Then $c+uk+vk^2$ bounds the design’s score at each allowed power. Nonnegative weights with exact mean 12 and variance within $\varepsilon$ of 12 give expected score at most $c+12u+156v+|v|\varepsilon$.

Let $W$ be the Poisson law conditioned on counts through 48 and $\tau$ an upper bound on the omitted probability. Conditioning changes the expectation of a bounded score by at most $2\tau$. Testing the column from $(0,0)$ against $s$ gives a lower bound on its 1-norm since $\|s\|_\infty\le1$. Subtracting the design’s upper score from the target’s lower score gives

$$
\|H-H_q\|_1\ge
\sum_{k=0}^{48} W_k(r_k-e_k)-2\tau-c-12u-156v-|v|\varepsilon.
$$

The rational comparisons in the script give a lower bound **above 0.1592** for exact variance and **above 0.1424** for tolerance 0.60. Folding has error below 0.20259 on every chain. Since $0.1424>0.7\times0.20259$, the proposed obstruction rules out a 30% reduction relative to folding on **each** chain in this class for $0\le\varepsilon\le0.60$. Folding itself need not meet those moment conditions. The score is a witness with no optimality claim. This bound alone does not exclude smaller improvements, and there is no claim that folding is always best.

### A matched control at the center of the band

The same support of 17 powers admits much smaller errors when we drop moment conditions. Here the comparison uses **one starting column**, the center specified above. The following are bounds for every allowed period and exterior.

| Design | Center column error |
|---|---:|
| Explicit weights without moment constraints | below 0.0850 |
| Explicit weights retaining the mean | below 0.1063 |
| Terminal folding | between 0.1468 and 0.1512 |
| Any weights retaining the mean with variance tolerance 0.60 | above 0.1424 |
| Any weights retaining both moments exactly | above 0.1592 |

Thus both exact moments force more error than folding at this start. The unconstrained example cuts the error by over 42% relative to folding. Every column has these comparisons on a homogeneous rectangular torus of width at least 17 and height at least 11 by translation. With arbitrary exterior rows, a different column can determine the full norm. Do not transfer the center comparison to that norm on a general grid.

The function `center_controls()` gives the two example weight vectors as integers divided by 10,000. They were selected numerically and are feasible witnesses, with no optimality claim. Here is a way to check the bounds without a solver. Use the conditioned count law $W$ through 48 and let $\delta_k=W_k-q_k$. In the folding comparison fold $W$ as well. The conditioning costs at most $2\tau$ in norm, or $4\tau$ when both sides are changed.

Let $U_k$ be the subprobability vector of unexited paths with horizontal displacement still unwrapped. Form $z=\sum_k\delta_kU_k$ and write $\Pi$ for reduction of the horizontal coordinate modulo the period. The true center error differs from $\|\Pi z\|_1$ by at most the conditioning cost plus $\sum_k|\delta_k|e_k$. This follows by the triangle inequality applied to all paths after exit, since both mixtures use the same chain. For upper bounds use $\|\Pi z\|_1\le\|z\|_1$. For the folding lower bound check periods 17 through 49 as before.

### Relation to polynomial approximation

The exact-moment feasible set has a classical interpretation. With $A=12(M-I)$, the polynomial $\sum_k q_k(1+z/12)^k$ matches $e^z$ through degree two precisely when the probability weights have mean and variance 12. This follows by taking two derivatives at zero. See [Ait-Haddou, Theorem 6.1](https://arxiv.org/pdf/1804.09972#page=22) for the general equivalence via Poisson moments and absolute monotonicity. In the endpoint rule, $J\ge D$ is just the chord inequality $\mathbb{E}_P\phi(X)\le L(\mathbb{E}_P X)$. For a Poisson law of mean $\lambda>0$ on the original count space and an integer cap $K\ge1$, the exact squared-moment condition reduces to $\lambda\le K-1$. The extra optimization here concerns total variation and induced norm error on the specified chains.

## Reproduce and question the argument

Run `python -B moment_bounds.py` in this directory with assertions enabled. Use standard Python 3 (tested on 3.12.7), with no external packages. Do not use `-O` or `-OO`. The [script](moment_bounds.py) has four parts.

1. **Finite problems.** Compare direct enumeration of target laws with the removal rule on 210 equally weighted four-observation multisets drawn from the integers $-1$ through 5. Target support is 0 through 4, the functions are $x^2$ and $x^4+x^2$, and tolerances are $0,3/2,24$. TV is linear on each piece split at the original masses. At a vertex, all but at most three coordinates are pinned at zero or their original masses, at most two when the moment constraint is slack. The removal problem has at most two active covering inequalities in addition to box bounds. The two computations agree on 1,260 problems, including 440 infeasible ones.
2. **Poisson arithmetic.** Enclose $e^{12}$ by summing through term 80 and bounding the remainder geometrically. The checker uses the full first and second moments to recover $A,D$ by subtraction. Capacities and thresholds here are affine in $e^{-12}$, so checking both endpoints suffices. The three printed pairs in units of $10^{-10}$ should be `2025820148 2025820149`, `3536220626 3536220627` and `30025933765 30025933766`.
3. **Band witness.** With $w_k=12^k/k!$ and $Z=\sum_{k=0}^{48}w_k$, use $W_k=w_k/Z$ and $\tau=(w_{48}/Z)\,12/(49-12)$ by a geometric tail bound. The `fast band` line prints about 0.15927036, 0.14245476 and 0.20258201. Only the printed summary uses floats. The comparisons use rational arithmetic.
4. **Center-column controls added after review.** The four additional lines give the folding lower and upper bounds (about 0.146816 and 0.151106), then the unconstrained and mean-preserving upper bounds (about 0.084978 and 0.106290). These comparisons use the specified starting column.

These checks exercise examples and numerical inequalities. They cannot establish the general proof or resolve priority.

### Related work and open priority questions

The threshold step uses the classical bathtub principle (Lieb and Loss, *Analysis*, Theorem 1.14). [Charalambous et al.](https://arxiv.org/abs/1301.4763) study total variation extrema under linear constraints. [Van Dijk, van Brummelen and Boucherie](https://doi.org/10.1016/j.peva.2017.09.008) discuss Markov-chain uniformization.

Earlier results may subsume parts of this argument. In particular, are the endpoint reconstruction and the one-sided tolerance conclusion already known in this generality? Reviewers could also check the slack case when an endpoint is removed, the distinction between fixed and chain-specific weights, and the exit and tail allowances in the band bound. Priority remains unresolved.
