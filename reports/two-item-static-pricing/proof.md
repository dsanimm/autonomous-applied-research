# A strict separation at every supply

Use the definitions in [Section 5 of Chawla, Dang, Huang and Wang](https://arxiv.org/pdf/2505.16054#page=14). All rates below are nonnegative and $k$ is an integer at least two. Let $p_i(a)=e^{-a}a^i/i!$, $F_j(a)=\sum_{i=0}^j p_i(a)$ and

$$
\mu_k(a)=\frac{\mathbb E\min\{\mathrm{Pois}(a),k\}}k,\qquad
\delta_k(a)=F_{k-1}(a).
$$

Write $\hat\mu(\lambda)=\mu_{2k}(\lambda)$ and

$$
\hat\delta(\lambda)=\sum_{i=0}^{2k-1}p_i(\lambda)\Pr\{\mathrm{Binom}(i,1/2)<k\},\qquad
f=(\hat\mu+\hat\delta)/2.
$$

Let $a$ be the crossing of $\mu_k$ and $\delta_k$, and $b$ the crossing of $\hat\mu$ and $\hat\delta$. Both are unique. Each $\mu_n$ increases strictly from zero to one, with derivative $F_{n-1}/n$. Each probability decreases strictly from one to zero. Let $b'$ be the stationary point of $f$. The quantities in the question are $\tau=\delta_k(a)$ and $\hat\tau=f(\max\{b,b'\})$. We will show $b'<b$ and $\hat\delta(b)<\tau$.

## 1. The stationary point

If $Y,Z$ are independent Poisson variables of mean $t$, conditioning on their sum gives

$$
\hat\delta(2t)=\Pr(Y<k,Y+Z<2k)=\sum_{y=0}^{k-1}p_y(t)F_{2k-1-y}(t).
$$

Differentiate using $p_y'=p_{y-1}-p_y$ with $p_{-1}=0$, and $F_j'=-p_j$. The boundary term is $-p_{k-1}F_{k-1}$ and the two diagonal half sums combine to $-p_{2k-1}(2t)$ by symmetry. Thus

$$
4f'(2t)= F_{2k-1}(2t)/k-p_{k-1}(t)F_{k-1}(t)-p_{2k-1}(2t).
$$

For a direct sign argument let $q_i=\Pr\{\mathrm{Binom}(i,1/2)<k\}$ for $i<2k$, and zero thereafter. In the basis $\lambda^i/i!$, the polynomial $2e^\lambda f'(\lambda)$ has coefficients $1/(2k)-(q_i-q_{i+1})$ for $0\le i<2k$. The losses are zero below $i=k-1$, then $\binom{i}{k-1}/2^{i+1}$ through $i=2k-2$, then $1/2$. The interior ratios are $(i+1)/(2(i-k+2))\ge1$ over the successive interior terms. Hence the nonzero coefficients change sign once, from positive to negative. Descartes' rule gives a unique positive root. To show $b'<b$ it suffices to find a negative derivative at a point below $b$.

## 2. The finite calculation

For each $2\le k<5000$ the [certificate](cert_hints.json) proposes two positive rationals $B,T$ as decimal strings. The [verifier](verify.py) uses 128-bit Arb balls, rejecting overlapping bounds. It checks

$$
\mu_k(B)>\delta_k(B),\quad
\hat\mu(2T)<\hat\delta(2T),\quad f'(2T)<0,\quad
\delta_k(B)-\hat\delta(2T)>0.00009314.
$$

Thus $a<B$ and $b'<2T<b$. The last expression is a lower bound on $\tau-\hat\tau$. It depends on the proposed points and need not equal the actual gap. All 4,998 inequalities of each type are checked. No accuracy assumption about how the hints were obtained is required.

For clarity, $F_{n-1}(z)=\Gamma(n,z)/\Gamma(n)$ and
$1-\mu_n(z)=(1-z/n)F_{n-1}(z)+(z/n)p_{n-1}(z)$.
The checker sums $\hat\delta$ by the binomial definition, using $q_{k-1}=1$ and the losses above. This is a separate calculation from the split-Poisson recurrence used in the initial search.

## 3. Bounds for large supply

Now let $k\ge K=5000$, $c=1.85$. We first prove $a<k-c\sqrt k$. At $a_0=k-c\sqrt k$, Cauchy–Schwarz applied to twice the positive part of $k-Y$ gives

$$1-\mu_k(a_0)\le\frac{c+\sqrt{c^2+1}}{2\sqrt k}<0.027952.$$

For $k\le j\le k+\lfloor1.5\sqrt k\rfloor$, Stirling's inequalities and $(1+u)\log(1+u)-u\le u^2/2$ for $u\ge0$ give

$$
p_j(a_0)\ge
\frac{\exp(-1/(12K))}{\sqrt{2\pi(k+1.5\sqrt k)}}
\exp\left(-\frac{(j-a_0)^2}{2a_0}\right).
$$

Set $A=1-c/\sqrt K$. In the variable $(j-a_0)/\sqrt{a_0}$ the left-endpoint rectangles of width $1/\sqrt{a_0}$ cover $[c/\sqrt A,c+1.5]$. The integrand is decreasing there. Therefore

$$
1-\delta_k(a_0)\ge
e^{-1/(12K)}\sqrt{\frac{A}{2\pi(1+1.5/\sqrt K)}}
\int_{c/\sqrt A}^{c+1.5} e^{-v^2/2}\,dv > 0.029066 .
$$

This proves the bound on $a$. Here and below, the displayed decimal inequalities are certified with outward enclosures in `verify.py`. The integral uses 200 equal intervals evaluated at their right endpoints.

Set $x=(k-a)/\sqrt k>c$, $D=1-\tau$, $F=F_{2k-1}(2a)$. With $u=(k-a)/a$ the inequality $(1+u)\log(1+u)-u\ge u^2/(2(1+u))$ follows by differentiation. Stirling then gives $p_k(a)\le e^{-x^2/2}/\sqrt{2\pi k}$. From index $k$ onward consecutive Poisson masses have ratio at most $a/k$. Summing the geometric bounds, and using the doubled version, yields

$$
D\le \frac{k}{k-a}p_k(a)\le \varepsilon=\frac{e^{-c^2/2}}{c\sqrt{2\pi}},
\qquad F\ge F_0=1-\frac{e^{-c^2}}{2c\sqrt\pi}.
$$

The central binomial bound $\binom{2k}{k}\ge4^k/(2\sqrt k)$ follows by induction starting at one. Consequently

$$\frac{p_{2k-1}(2a)}{p_{k-1}(a)}
=\frac{4^k}{\binom{2k}{k}}p_k(a)\le R=\sqrt{2/\pi}\,e^{-c^2/2}.$$

## 4. A point where both two-item functions are below the one-item value

Take $Y,Z$ independent with mean $a$ as in Section 1. The same geometric comparison gives $\mathbb E[(Z-k)_+]\le aD/(k-a)$. Pooling the two capacities helps only when one count exceeds $k$ and the other falls short. By symmetry,

$$
d_1=\hat\mu(2a)-\mu_k(a)
=\frac1k\mathbb E[\min(Z-k,k-Y)\mathbf1_{\{Y<k,Z>k\}}]
\le U=\frac{\tau aD}{k(k-a)} .
$$

Put $\Delta=2kU/F$ and $\lambda_0=2a-\Delta$. We have $\Delta/(2a)\le\varepsilon/(c\sqrt K F_0)<0.000300$. Strict concavity puts $\hat\mu(\lambda_0)$ below the tangent value $\hat\mu(2a)-\Delta F/(2k)\le\tau$.

The probability lost from the one-item term at rate $2a$ is $d_2=\Pr(Y<k,Y+Z\ge2k)$. Since $a<k-1$, both relevant masses in the derivative formula increase up to $a$ as functions of the half-rate. Thus

$$
\hat\delta(\lambda_0)\le\tau-d_2+\frac{\Delta}{2}\left(p_{k-1}(a)+p_{2k-1}(2a)\right).
$$

The added term divided by $p_k(a)D\sqrt k$ is at most $(1+R)/(cF_0)<0.621542$. We show the loss is larger. Factorial cancellation with $Y=k-j$, $Z=k+j+s$ gives

$$
d_2=p_k(a)\sum_{s\ge0}p_{k+s}(a)\sum_{j=1}^{k}G_j(s),
\qquad G_j(s)=\prod_{i=1}^{j}\frac{k-i+1}{k+s+i}.
$$

Each $G_j$ is decreasing and convex, since its logarithm is convex. Conditional on $Z\ge k$ the mean overshoot is at most $\bar s=a/(k-a)$. Jensen gives $d_2\ge p_k(a)D\sum_j G_j(\bar s)$. For $j\le J=\lfloor2\sqrt k\rfloor$, the inequality $\log(1+z)\le z$ gives

$$\log G_j(\bar s)\ge-\frac{j(\bar s+j)}{k-J+1}.$$

Use $\bar s<\sqrt k/c$ and $\gamma=1/(1-2/\sqrt K)$. The rectangles starting at $j/\sqrt k$, $1\le j\le J$, cover $[1/\sqrt K,2]$. Hence

$$
\frac{d_2}{p_k(a)D\sqrt k}\ge\int_{1/\sqrt K}^2 e^{-\gamma(v^2+v/c)}\,dv > 0.639981 .
$$

The final inequality uses a 400-bin right-endpoint lower sum. Thus $\hat\delta(\lambda_0)<\tau$ as well. By monotonicity, the value where the two functions cross is below $\tau$ whichever side of $\lambda_0$ contains $b$.

## 5. The stationary point comes first

Set $w=0.8/(k-a)<1/2$ and $t=a(1-w)$. For every $j\ge k$, the ratio $p_j(t)/p_j(a)=e^{aw}(1-w)^j$ is at most $e^{-0.8}$. At doubled rates, the bound is $e^{-1.6}$ for $j\ge2k$. Since $Y+Z\ge2k$ requires at least one count at least $k$, a union bound gives

$$1-\hat\delta(2t)\le(e^{-0.8}+2e^{-1.6})D<0.853123D.$$

The overshoot bound gives $1-a/k=D-\mathbb E[(Z-k)_+]/k\ge(1-1/(k-a))D$. Therefore
$1-\hat\mu(2t)\ge1-a/k>0.992355D$ and $2t<b$.

Finally $D\ge(1-a/k)\tau$ from the expression for $1-\mu_k(a)$, while $D\le a p_{k-1}(a)/(k-a)$. Hence $kp_{k-1}(a)\ge(k-a)^2\tau/a>c^2\tau$. As $\log(1-w)\ge-w-w^2$,

$$
kp_{k-1}(t)F_{k-1}(t)\ge e^{-0.8-0.64/c^2}c^2(1-\varepsilon)^2>1.17810.
$$

Section 1 now gives $f'(2t)<0$, so $b'<b$. This completes the proof of $\hat\tau<\tau$.

[Theorem 10](https://arxiv.org/pdf/2505.16054#page=14) gives hard two-item instances up to arbitrary positive slack. Taking slack smaller than this separation rules out the single-item guarantee. The exact optimal guarantee for two items does not follow.
