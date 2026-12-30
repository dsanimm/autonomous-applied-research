# A complete-catalogue comparison

[Overview](README.md) · [Proof](proof.md) · [Review history](outside_check.md)

## Model

Let $M_1,\ldots,M_N$ be independent continuous magnitudes from the same distribution. For a fixed threshold $m_0$ and $\beta>0$ assume

$$\Pr(M_i-m_0>x)=e^{-\beta x}\qquad(x\ge0),\qquad b=\beta/\log(10).$$

Here $\log$ is the natural logarithm. Observe all $N$ magnitudes in order. Use a **zero difference threshold**, no spatial restriction and no maximum lag other than the end of the sequence. A reference with no later increase contributes nothing.

- The adjacent rule uses $(i,i+1)$ whenever $M_{i+1}>M_i$.
- The next-larger rule uses $(i,k)$ with the first $k>i$ such that $M_k>M_i$.

In either case estimate $\beta$ by the number of pairs divided by the sum of their positive differences. An estimate requires at least one pair. Let $K$ count adjacent pairs. For the next-larger rule write $n_k$ for the number of pairs ending at $k$, $A=\sum n_k$, and $Q=\sum n_k^2$.

## Result

As $N$ grows, $A/N\to 1$, $K/N\to 1/2$ and $Q/N\to 3$ in probability. The limiting distributions of $\sqrt{N}(\widehat\beta/\beta-1)$ are centered normal with variance **3** for next-larger pairs and **2** for adjacent pairs. The same relative statement holds for $b$.

For the next-larger estimator a consistent estimate of the asymptotic standard error is $\widehat\beta\sqrt Q/A$. A calculation treating pairs as independent exponential differences would use $\widehat\beta/\sqrt A$ and miss a factor tending to $\sqrt 3$. This comparison does not evaluate the bootstrap implemented in SeismoStats. The theorem gives asymptotic distribution scales. It asserts neither a finite-sample variance formula for the reciprocal estimate nor a guaranteed confidence interval.

## Prior work

[Van der Elst (2021)](https://doi.org/10.1029/2020JB021027) introduced the adjacent positive-difference approach. [Lippiello and Petrillo (2024), §3.3](https://doi.org/10.1029/2023JB027849) developed the first-higher-event approach with options including a lag limit. We use its unrestricted, continuous, zero-margin case. Their results in other settings can involve different selection rules.

[SeismoStats documentation](https://seismostats.readthedocs.io/latest/user/estimate_b.html) already warns that extra differences need not reduce variance. The [SeismoStats paper](https://arxiv.org/pdf/2511.04521#page=13) also discusses uncertainty and the use of a bootstrap. This note gives an explicit calculation for one idealized model. Its priority is open. It supplies no evidence about spatial selection, rounding, catalogue incompleteness, time dependence or earthquake forecasting.
