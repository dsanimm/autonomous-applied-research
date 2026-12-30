# Why the two limiting variances differ

[Statement and assumptions](claim.md) · [Counting check](verify.py)

## 1. Group by the closing event

Subtract the common threshold from the independent continuous magnitudes. Each $M_k$ now has the exponential law of rate $\beta$. The past $\mathcal F_{k-1}$ determines the open references

$$O_k=\{i<k:M_j\le M_i\text{ for all } i<j<k\}.$$

The next-larger rule closes every $i\in O_k$ with $M_k>M_i$. Write $n_k$ for the count, $A=\sum_{k=1}^N n_k$, $Q=\sum_{k=1}^N n_k^2$ and $S$ for the total of the positive differences on closed pairs. Define

$$X_k=\sum_{i\in O_k}\mathbf{1}_{M_k>M_i}(M_k-M_i-1/\beta).$$

Conditional on the past and on closing a given reference, its excess is exponential by memorylessness. Thus the conditional mean of $X_k$ given the past is zero. For the second moment, take any ordered pair of open references with $M_i\ge M_j$, allowing $i=j$. They both close exactly when $M_k>M_i$. Given the past and that event, put $Y=M_k-M_i$ and $c=M_i-M_j$. Then

$$\mathbb E[(Y-1/\beta)(Y+c-1/\beta)\mid\mathcal F_{k-1},M_k>M_i]=1/\beta^2.$$

Multiply by the conditional probability of joint closure and sum over all ordered pairs. This gives

$$\mathbb E[X_k^2\mid\mathcal F_{k-1}]=\beta^{-2}\mathbb E[n_k^2\mid\mathcal F_{k-1}].$$

The martingale differences are uncorrelated across endpoints. Consequently $\mathbb E[(S-A/\beta)^2]=\mathbb E[Q]/\beta^2$ exactly. This is a score identity. It does not give the finite-sample variance of the reciprocal estimate $A/S$.

For the adjacent rule, keep just reference $k-1$ for $k\ge2$. The argument applies with a count that is zero or one. Denote its total count by $K$ and total difference by $S_+$. A next-larger pair ends at $k$ exactly when the last step is an increase. Indeed, all earlier open references are at least as large as $M_{k-1}$. Thus $K$ is also the number of distinct endpoints used by the next-larger rule.

## 2. Two ways to check the counts

**Finite sample.** All orders of the $N$ magnitudes are equally likely. The references with no later increase are right-to-left maxima. Their expected number is the harmonic number $H_N=\sum_{i=1}^{N}1/i$. Hence $\mathbb E A=N-H_N$, and $\mathbb E K=(N-1)/2$ by symmetry.

To count unordered pairs of references closed together by $k$, let their lags be $r>s\ge1$. Among the $r+1$ values ending at $k$, the final value must be largest and the first must be second largest. The reference at lag $s$ must be the largest of the last $s$ values before $k$. These conditions are sufficient as well. The probability is $1/[(r+1)rs]$. Summing over $s$, over the $N-r$ possible endpoints, and using $n^2=n+2\binom n2$ gives

$$\mathbb E Q=\mathbb E A+2\sum_{r=2}^{N-1}\frac{(N-r)H_{r-1}}{r(r+1)}.$$

The [script](verify.py) checks all three identities by exact enumeration.

**Stationary past.** Extend the iid sequence in both directions. Scanning backwards from just before event $k$, a reference is open precisely when it sets a new record in that scan. Count the record heights strictly below $M_k$. The first height is exponential. Each next record exceeds the previous one by a fresh independent exponential increment, by independence of future draws in the scan and memorylessness on crossing that height. Therefore the stationary count $n_k^\infty$ conditional on $M_k=m$ is Poisson with mean $\beta m$. Mixing over $M_k$ gives

$$\Pr(n_k^\infty=j)=\int_0^\infty e^{-2u}\frac{u^j}{j!}\,du=2^{-j-1},\qquad j=0,1,\ldots.$$

Its mean is 1 and second moment is 3. The stationary adjacent count has first and second moments $1/2$.

## 3. From counts to the estimates

The stationary counts, their squares and their conditional second moments given the infinite past are integrable functions of a shift of an iid sequence. Their averages converge by ergodicity. For the sample starting at event 1, the omitted references only decrease the counts. For an endpoint with $k-1$ earlier observations, its count has the coupled distribution of a backward scan truncated after $k-1$ values. These truncated counts increase to the full count. Thus the expected discrepancies of counts and squares vanish by domination, and so do the expected discrepancies of their averages. The same holds for the conditional second moments by conditioning on the full past, since each finite count uses only the finite history and the independent current event.

It follows that $A/N\to1$, $Q/N\to3$, and the conditional variance sum for $\sum X_k$ divided by $N$ tends to $3/\beta^2$ in probability. For the adjacent rule the corresponding limits are $1/2$, $1/2$ and $1/(2\beta^2)$. To verify conditional Lindeberg, bound the absolute score at each endpoint by $n_k^\infty(M_k+1/\beta)$, which has finite fourth moment by the exponential and geometric tails. For any $\epsilon>0$, the expectation of the conditional squared tail sum above $\epsilon\sqrt N$, divided by $N$, is at most a constant times $1/(\epsilon^2 N)$.

The martingale central limit theorem now gives $(S-A/\beta)/\sqrt N\Rightarrow\mathcal N(0,3/\beta^2)$, and $(S_+-K/\beta)/\sqrt N\Rightarrow\mathcal N(0,1/(2\beta^2))$. Divide by the respective count per event and apply the delta method for the reciprocal. This yields

$$\sqrt N\left(\frac{A/S}{\beta}-1\right)\Rightarrow\mathcal N(0,3),\qquad
\sqrt N\left(\frac{K/S_+}{\beta}-1\right)\Rightarrow\mathcal N(0,2).$$

The event of no usable pair has probability $1/N!$, so one may assign an arbitrary value there for the limit argument. The next-larger standard error estimate $(A/S)\sqrt Q/A$ divided by $\beta\sqrt{3/N}$ tends to one in probability. Replacing $\beta$ and its estimator by their values divided by $\log(10)$ gives the same relative limits for the Gutenberg–Richter $b$-value.
