> **What this is.** The report of GPT-6.2 Sol, the outside model that checked this result and tried to find faults in it. It was written **before the final corrections**, so some points below were fixed afterwards. The current statement is in [claim.md](claim.md). Files that the report mentions but that are not in this folder were the checker's own working files.

# Referee report

| Claim | Verdict on the submitted proof |
| --- | --- |
| $\pi\sigma^2\le B(M)=M(5+2M)^2/16-3M^2$ for $1/4\le M\le1$ | **GAP that you can fix.** Proof.md line 14 needs a verification argument for a control with singular variation. |
| Exact supremum $B(M)$ at each $M\in[1/4,5/6]$ | **GAP that you can fix.** This also needs a lower-bound sequence with AP exactly $M$. |
| Overall supremum $3/8$ | **GAP that you can fix.** The upper half inherits the line 14 gap. The unadjusted sequence already suffices for the unrestricted lower half. |

The repairs below establish all three statements. The most serious gap is the fixed-AP claim. The submitted lower-bound sequence lies outside its target AP class for every positive prevalence when $M<5/6$.

## Jiang, monotonicity, and the small-prevalence limit

I opened the versioned primary source and checked Definition 2.2, Remark 2.3, Theorems 3.1 and 3.3, Proposition A.9, and Proposition B.1 with its proof. Proposition B.1 applies at each $0<\pi<1$ to i.i.d. data with a continuous marginal score CDF. With $C=h_1$, it gives $\int(r-M)^2+2\int[(r-M)C+r(1-r)A]$. The rewrite in proof.md line 3 is correct. On $q>0$, $A,C$ are locally absolutely continuous and $(qAC)'=AC-rC-r(1-r)A$ a.e. The endpoint terms vanish since $A(1)=C(1)=0$, $A\le\log(1/q)$, and $C\le\log(1/q)/4$. Tonelli gives $\int C=\int r(1-r)$. Jiang's own small-prevalence example uses a different score distribution. The proposition applies at each positive prevalence here, and the convergence argument below passes to the limit in $\pi\sigma^2$. The sample size tends to infinity at each fixed prevalence before taking that limit. [Jiang, arXiv:2612.21154v1](https://arxiv.org/html/2612.21154v1)

Proof.md line 4 and claim.md line 5 hold if the posterior admits a nondecreasing version. Enlarging an upper score tail adds scores no higher than the scores already in the tail. The mean posterior of the new mass is at most the old tail mean. A gap in positive score support still gives a monotone positive quantile, so the same argument applies. Values at isolated recalls do not enter either integral.

## Lower bound

**Gap, proof.md line 8.** Fix a target $M$, put $c=(5+2M)/8$ and $a_0=M/c$, and choose $0<\pi<c$. For a putative top positive share $a$, take a uniform tail score $U=1-S$ and use posterior $c$ on $U<b=a\pi/c$ and $d=\pi(1-a)/(1-b)$ thereafter. Then $0\le d<c$, the positive mass is $\pi$, and the first block holds a share $a$ of the positives. For $a<1$, the recall curve is $r_{\pi,a}=c$ on $q\le a$ and
$$
r_{\pi,a}(q)=\frac{\pi q}{b+(q-a)(1-b)/(1-a)}\qquad(q>a).
$$
Thus $M_\pi(a_0)>ca_0=M$ whenever $a_0<1$. For instance, $c=3/4$ and $a_0=2/3$ give AP strictly greater than $1/2$ at every $0<\pi<3/4$.

**Repair.** For $a_0<1$ and $0<\pi<M$, $M_\pi(a)$ is continuous on $[0,a_0]$ by the displayed curve and domination by $c$. It equals $\pi$ at $a=0$ and exceeds $M$ at $a=a_0$. The intermediate value theorem gives $a_\pi$ with $M_\pi(a_\pi)=M$. Uniformly in $0\le a\le a_0$, the integral on $q>a$ is at most $\delta+\pi/((1-\pi/c)\delta)$ for $0<\delta<1$, by splitting at $q=a+\delta$. Taking $\delta=\sqrt{\pi}$ proves $a_\pi\to a_0$. The precision curves then converge to the rectangle at every $q\ne a_0$. At $a_0=1$, take $a=1$ and $d=0$ at every $\pi<c$. Precision is $c$ a.e. and AP is exactly $c=5/6$.

**Continuity and value.** For a.e. convergence of $[0,1]$-valued curves, dominated convergence gives convergence of $A(q),C(q)$ for each $q>0$. The integrable bound $\log^2(1/q)/4$ for $AC$ then gives convergence of $J$ along with bounded convergence of the other terms and AP. On the limiting rectangle, $A=c\log(a_0/q)$, $C=c(1-c)\log(a_0/q)$ for $q<a_0$, and both are zero elsewhere. Since $\int_0^{a_0}\log^2(a_0/q)\,dq=2a_0$, the variance functional is $a_0c^2[5-4c-a_0(3-2c)]=B(M)$. Also $a_0\le1$ iff $M\le5/6$.

## Upper bound

Proof.md lines 12–13 are correct. Under $q=e^{-t}$, $dq=-e^{-t}dt$, $A(t)=\int_0^t v$, and $C(t)=\int_0^t v(1-v)$. The monotonicity of $v$ gives $C\ge(1-v)A$. The added $\lambda(v-M)$ integrates to zero. The constant-control value $G$ follows by substituting $A+us,\ C+u(1-u)s$ into $g$ and integrating against $e^{-s}ds$ using moments $1,1,2$.

**Gap, proof.md line 14.** Local Lipschitz continuity in $A,C$ and the sign of jumps alone leave open the singular continuous variation from a monotone control. The upper derivative of the maximum also needs justification at ties.

**Repair.** Use the right-continuous version of $v$, including $v(0)=v(0+)$, and write $\Phi(t)=\phi(A(t),C(t),v(t))$. Maxima exist by compactness. On each compact time interval the Lipschitz constant in $A,C$ is uniform over $v$ because the partial derivatives of $G$ are bounded uniformly over $0\le u\le1$. Uniform local Lipschitz continuity of $G$ in $u$ also gives continuity of the maximum as the interval endpoint $v$ changes. Hence $\Phi$ is right-continuous. For $s<t$, replacing $v(t)$ by $v(s)$ can only increase $\Phi(t)$, and the state change contributes at most $K(t-s)$ for a finite local $K$. Thus $\Phi(t)-Kt$ is nonincreasing, $\Phi$ has locally bounded variation, and the singular part of $d\Phi$ is nonpositive. This covers both jumps and singular continuous variation.

At a.e. $t$, $A,C,\Phi$ are differentiable and $A'=v,\ C'=v(1-v)$. For $h>0$ freeze $v(t)$ in the maximum at $t+h$, giving an upper bound on $\Phi(t+h)$. Any subsequential limit of its maximizers as $h\downarrow0$ is a maximizer at $t$ by continuity and compactness. Subtract $\Phi(t)$ and divide by $h$. The contribution from the state change gives
$$
\Phi'(t)\le\max_{u\in\operatorname{argmax}G}\{vG_A(u)+v(1-v)G_C(u)\}\le\Phi(t)-g(t).
$$
The last inequality uses $T\ge0$ for every maximizer. The absolutely continuous derivative and singular measure of $e^{-t}\Phi(t)+\int_0^t e^{-s}g(s)\,ds$ are both nonpositive. Finally $0\le A\le t,\ 0\le C\le t/4$ imply $|\Phi|+|g|=O(1+t^2)$, so the discounted boundary term vanishes and the integral converges.

### Cases in proof.md lines 15–20

The identities for $T,G',R$ check out. When $u=v$, $T=0$ identically, including when $u=v=1$.

1. **Line 17, $u=1>v$.** Maximality gives the one-sided sign $G'(1)\ge0$. The part of $R$ independent of $A$ interpolates between $8(1-c)\ge1$ and $2$. The $A$ term is nonnegative. In cases 2–4, $v<u<1$ allows both interior derivative tests.
2. **Line 18, $u\ge c$.** The endpoints of the affine part in $v$ are $8u(u-c)\ge0$ and $2u(3u-2)>0$ since $3c-2\ge1/16$. The $A$ term is nonnegative. This includes $u=c$.
3. **Line 19, $c/3<u<c$.** Stationarity and the path inequality give $As\ge2(3u-c)(c-u)>0$ for $s=2u+v-2$, so $w=3u-2>s>0$. The rewrite of the $A$-free term is exact. When $u\ge2c-1$, both terms are nonnegative. Otherwise $u>2/3,\ c>5/6,\ u<3/4$. Using $c\le7/8$ gives $4(u+1-2c)>-1/3$ and $4c-2-u>7/12$. For $s\ge2w/7$, the second term covers the shortfall $w/3$. For $s<2w/7$, $(w-s)/s>5/2$, $3u-c>9/8$, and $c-u>1-c\ge1/8$, giving $2A(u-v)>45/32>15/16>w/3$.
4. **Line 20, $u\le c/3$.** Curvature gives $A\ge4c-6u$, stationarity and $C\ge0$ give $A(1-2u)\le2(3u-c)(u-c)$, and $1-2u\ge5/12$. The difference printed in the proof equals $2c-4c^2/3+6(c/3-u)(1-c/3-u)>0$, including at $u=c/3$. No such interior maximizer exists.

For $A=C=0$, the sign of $G'$ is negative on $(0,c/3)$, positive on $(c/3,c)$, and negative on $(c,1)$. The maximum is $G(0)=G(c)=B(M)$. The case margins cover both $M=1/4$ and $M=1$. At $M=1$, $r=1$ a.e. gives $J=0$ and $B(1)=1/16$.

## Overall supremum

Proof.md line 10 is correct. Jiang's Theorem 3.3(i) gives $J\le2M-3M^2<5/16$ for $0<M<1/4$, since the right side is increasing there. The derivative of $B$ and the reported roots give the unique maximum $B(1/2)=3/8$ on $[1/4,1]$. The repaired family approaches that value at exactly $M=1/2$. The original family suffices when AP can vary. [Jiang, arXiv:2612.21154v1](https://arxiv.org/html/2612.21154v1)

The supremum at $M=1/2$ is a limit. Indeed $r(q)\ge\pi q$ implies $v(0)\ge\pi$, and monotonicity gives $v(0)\le M<c$. Thus the unique initial maximizer is $u=c$, where $T=2v(0)(c-v(0))(3c-2)>0$. By right-continuity and compactness, all maximizers have uniformly positive residual over a short initial interval. The verification inequality is then strict over that interval for each positive prevalence.

## Checks run

- Ran python -B -S out/referee_checks.py exact. All 3,125 rational grid points and all branch endpoint and constant checks passed. The polynomial identities have degree at most four in each independently varied coordinate, so five rational nodes per coordinate certify the identities. The case inequalities are given above.
- Ran python -B -S out/referee_checks.py numerical with seed 261221154. Tested 12,000 random distributions with 2–12 posterior blocks and 3,132 targeted two-block distributions at fixed AP and prevalences from $10^{-12}$ to $0.2$. The left endpoint of each block after the first satisfies $\eta\le\rho$ and hence precision is nonincreasing throughout that block. Used Jiang's Proposition A.9 to integrate the squared influence function by label. Used eight-point Gauss–Legendre quadrature in log-tail coordinates and exact exponential moments on the top block. The constant-posterior and perfect-separation controls passed. [Jiang, arXiv:2612.21154v1](https://arxiv.org/html/2612.21154v1)
- The closest random draw had $M=0.835603891159811$ and $J-B=-2.07\times10^{-5}$. The closest targeted draw appeared to exceed the bound by $3.89\times10^{-16}$ in double precision. Re-evaluation of the same score distribution by closed-form influence-function moments at 70-digit precision gave $J-B=-1.98\times10^{-17}$. The largest tested value was $0.3749999999975209$ at $M\approx0.5,\ \pi=10^{-12}$. No counterexample was found.
- The first memory check showed 311,596 KiB free. Execution waited for the 1.5 GiB threshold. The completed checks used sequential, single-threaded standard-library Python and took under five seconds each. An initial numeric control used exact floating-point equality for zero, which I corrected to a rounding tolerance before the successful runs.
