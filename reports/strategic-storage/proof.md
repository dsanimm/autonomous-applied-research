# Welfare from a battery facing two demand levels

We use the deterministic two-interval model in [Jiang, Nie and Skoulakis, Definition 2 and Section 4.2](https://arxiv.org/pdf/2602.19660v3#page=8). The welfare comparison concerns **cost savings relative to no battery**. Throughout, $d=1$ or $d$ is any real number at least $2$. Put

$$c=\left(\frac{d}{d+1}\right)^{d+1}.$$

We prove that every profit-maximizing policy realizes at least $1-c$ of the optimal saving and that the fraction is sharp.

## From two loads to one variable

The price at net load $z$ is $\alpha z^d$ and its integrated cost is $\alpha z^{d+1}/(d+1)$, with $\alpha>0$. There are two intervals, and the policy is constant on each one. Discharge $B$ is positive when it reduces net load. We keep the box constraint $0\le D-B\le1$, nonanticipation and the balance $\int B=0$. There are no other storage constraints. Equal demands or zero duration in one interval are trivial cases with ratio one by convention.

Divide both demand levels and both battery actions by the higher demand. This factors out the same positive constant from profit and welfare. The original upper bound on net load can exceed one in these new units. We will only need net loads between the two demand levels.

Write the normalized high and low demands as $1$ and $x-b$, where $0<x<1$ is the mean. Set $a=1-x$ and let the high interval have duration $t$. Then $0<b\le x$, $ta=(1-t)b$ and every balanced policy uses discharges $ka,-kb$ for some real $k$. Thus

$$N_1=1-ka,\qquad N_2=x-(1-k)b.$$

The entire interval $0\le k\le1$ is feasible. Profit is $\alpha ta k(N_1^d-N_2^d)$. Its sign on the feasible set is that of $k(1-k)$, since $N_1-N_2=(1-k)(a+b)$. Every maximizer $k_*$ lies strictly inside the interval. Convexity makes $k=1$ optimal for cost savings, as it flattens both net loads to the mean. Write $W(k)$ for savings. Direct differentiation gives

$$W'(k)=\alpha ta(N_1^d-N_2^d).$$

Set $M=1/(1-k_*)$, $A=a/(Mx)$, $B=b/(Mx)$, now using $B$ for a scalar. We have $M>1$, $A>0$ and $0<B\le1/M$. Substitute $s=M(1-k)$ and put $H(s)=(1+As)^d-(1-Bs)^d$. Integration and the profit first-order condition give

$$1-\frac{W(k_*)}{W(1)}=\frac{\int_0^1 H(s)\,ds}{\int_0^M H(s)\,ds},\qquad H(1)=(M-1)H'(1).$$

The denominator is positive. For $d=1$, $M=2$ and the lost fraction is $1/4$. The remaining proof assumes $d\ge2$.

## Separate the two terms

Write $\kappa=d(M-1)-1$. Since
$H(1)-H'(1)/d=(1+A)^{d-1}-(1-B)^{d-1}>0$,
the first-order condition gives $\kappa>0$. It also gives

$$F(A)=F(-B),\qquad F(z)=(1+z)^{d-1}(1-\kappa z).$$

The right side at $-B$ is positive, so $A<1/\kappa$. We need the expression
$S=(d+1)\left(c\int_0^M H-\int_0^1 H\right)$
to be nonnegative. Integrate, then add the zero term $(d+1)(1-cM)(F(A)-F(-B))$. This yields

$$S=\frac{Q(A)}{A}+\frac{Q(-B)}{B},$$

$$Q(z)=c\big((1+Mz)^{d+1}-1\big)-\big((1+z)^{d+1}-1\big)+(d+1)(1-cM)zF(z).$$

We show $Q(z)\ge0$ throughout $[-1/M,1/\kappa]$. Let $u=z/(1+z)$, $r=(1+Mz)/(1+z)$, $w=d+1-dr$. Then $u<1$, $0\le r\le(d+1)/d$, $w\ge0$ and $r-1=(M-1)u$. Expanding gives

$$\frac{Q(z)}{(1+z)^{d+1}}=cr^{d+1}-1-c(d+1)(r-1)w+(1-c)\big((1-u)^{d+1}+(d+1)wu\big).$$

This holds directly at $z=0$ and at $z=-1/M$. For $w>0$, the last bracket is minimized over $u<1$ at $1-u=w^{1/d}$. For $w=0$ its infimum is zero as $u$ tends to one from below. Thus the expression is at least

$$L(r)=cr^{d+1}-1+(d+1)w(1-cr)-d(1-c)w^{1+1/d}.$$

## A sign argument for every real degree at least two

At $r=1$, $L=L'=0$. Also $L((d+1)/d)=0$. In the interior,

$$\frac{L''(r)}{d(d+1)}=g(r)=c(2+r^{d-1})-(1-c)w^{1/d-1}.$$

We have $8/27\le c<1/e$, since $(\log c)'=1/d-\log(1+1/d)>0$ and $c$ tends to $1/e$.

For $0\le r\le1$, put $z=d(1-r)$, so $w=1+z$. If $z\ge1/2$, then $27g\ge16-19\sqrt{2/3}>0$. If $z<1/2$, Bernoulli's inequality gives $r^{d-1}\ge1-(d-1)z/d>1/2$, so $27g>20-19>0$. Strict convexity gives $L(r)>0$ to the left of one.

For $1<r<(d+1)/d$ we have $0<w<1$ and
$r^{d-2}\le e^{1-w}\le1/w\le w^{1/d-2}$.
Consequently
$g'(r)=(d-1)(cr^{d-2}-(1-c)w^{1/d-2})<0$.
The function $g$ starts positive and tends to minus infinity. Thus $L'$ first increases from zero, then decreases. Since $L$ returns to zero at the right endpoint, it is positive between the two zeros. This proves the desired bound for **every** profit maximizer, with no assumption of uniqueness.

## Why the bound is sharp

Use demands $1,0$ with peak duration $x\downarrow0$. The revenue divided by $\alpha x(1-x)$ is
$k[(1-k+kx)^d-(kx)^d]$.
This converges uniformly on $[0,1]$ to $k(1-k)^d$, with unique maximizer $1/(d+1)$. Compactness therefore forces every sequence of maximizers to converge there. The saving divided by $\alpha x/(d+1)$ is
$1-(1-k+kx)^{d+1}-(1-x)x^d k^{d+1}$,
which converges uniformly to $1-(1-k)^{d+1}$. The fraction saved at a profit maximizer tends to $1-c$. This is a supremum statement about the ratio of optimal to achieved savings. It does not require an instance attaining the supremum.

For integer degrees, the example is the one from [Theorem 11](https://arxiv.org/pdf/2602.19660v3#page=12). The matching upper bound is the step the conjecture asks for.
