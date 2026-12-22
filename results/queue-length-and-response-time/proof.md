# Proof

## Setting
Arrivals occur at times T_i of a stationary Poisson process of rate λ>0 on the real line. Job i is present on [T_i, D_i), W_i = D_i − T_i ∈ [0,∞). There is a filtration (F_t) such that the arrival process is adapted, arrivals after t are independent of F_t, and each D_i is a stopping time ("departures do not use future arrivals"; sizes, random choices and the past may all be in F_t). Everything is jointly stationary and 0 < L = E N(0) < ∞.

E° is the average over a typical job: E°[g] = λ^{-1} E Σ_{i: 0<T_i≤1} g_i. Let A_i(s) be the number of arrivals in (T_i, T_i+s], and A_i = A_i(W_i). An arrival at the very instant D_i (for example one that triggers the departure) is counted in A_i. Little's law is L = λE°W.

**Fact P.** For a predictable process X ≥ 0, E Σ_j X(T_j) = λ E∫X(s)ds. (Arrivals have F-intensity λ.)

## 1. Convex order
Let f be convex on {0,1,2,…} and Δ(k)=f(k+1)−f(k), which is nondecreasing. The argument below is run for f(0)=0 and Δ ≥ 0. It covers f(n)=n, for which it gives E N = E°A. A general f then follows by subtracting f(0)+Δ(0)n, which changes both sides equally.

*Rank identity.* Suppose m jobs are present at t. For a present job i let B_i be the number of present jobs that arrived after i. The B_i are 0,1,…,m−1, each once. So f(N(t)) = Σ_{i present} Δ(B_i(t)).

*Averaging.* Integrate over t∈[0,1]. By stationarity, the time jobs spend present in [0,1] can be reassigned to the interval of their arrival (mass transport), hence
 E f(N) = λ E° ∫_0^W Δ(B(s)) ds,   (1)
with B(s) the number of younger jobs present s after the job's arrival. 

*Comparison.* Younger jobs present have arrived since, so B(s) ≤ A(s), and
 E f(N) ≤ λ E° ∫_0^W Δ(A(s)) ds.   (2)

*Arrivals during W.* Going up one arrival at a time, f(A_i) = Σ_{j: T_i<T_j≤D_i} Δ(N(T_i,T_j)), where N(T_i,T_j) counts arrivals strictly between. The process X(s) = Σ_{i:0<T_i≤1} 1{T_i<s≤D_i} Δ(N(T_i,s)) is adapted and left-continuous, so predictable. Fact P gives
 E° f(A) = λ E° ∫_0^W Δ(A(s)) ds.   (3)
With f(n)=n, (1) and (3) both equal λE°W = L, so E°A = E N = L. (2) and (3) give E f(N) ≤ E° f(A), where both sides may be +∞. ∎

If jobs leave in arrival order, every later arrival is still present while i is, so B=A and equality holds for all f; then N and A have the same law.

## 2. Standard deviations
Given F_{T_i}, the later arrivals are Poisson and W_i is a stopping time with finite conditional mean (since E°W<∞). Put M = A − λW. Stopping the martingale A(s)−λs at W∧t gives E[M_{W∧t}²|F_{T_i}] = λE[W∧t|F_{T_i}]. These martingales are L²-bounded, so letting t→∞,
 E°M = 0, E°M² = λE°W = L.   (4)
If E°W² = ∞ the bound is trivial. Otherwise A − L = λ(W − E°W) + M, and the triangle inequality in L²(E°) with part 1 (f(n)=n², equal means) gives
 sd(N) ≤ sd(A) ≤ λ sd(W) + √L. 
The same argument without centring gives √E N² ≤ λ√E°W² + √L.

## 3. Normalised mean excess
A/L = W/E°W + M/L. Since (x+y)^+ ≤ x^+ + y^+, E°M=0 and E°|M| ≤ √L, we have E°(M/L)^+ = E°|M|/(2L) ≤ 1/(2√L). Part 1 with f(n)=(n/L−k)^+ gives
 E(N/L−k)^+ ≤ E°(W/E°W−k)^+ + 1/(2√L).

## 4. Exponential decay
**Bound.** Let z>1, p>1. The exponential martingale stopped at W satisfies E° z^{pA}e^{−λ(z^p−1)W} ≤ 1 (Fatou). By part 1 with f(n)=z^n and Hölder's inequality with exponents p and p/(p−1),
 E z^N ≤ E° z^A ≤ (E° exp{λ(z^p−1)W/(p−1)})^{(p−1)/p}.   (5)
Suppose E°e^{θW}<∞ for all θ<γ, and g=γ/λ. The right side is finite if z^p−1 < (p−1)g, i.e. ln z < h(p) := ln(1+(p−1)g)/p. With y = 1+(p−1)g, h'(p)=0 reads gp = y ln y; and gp = g+y−1, so y ln y − y + 1 = g. The left side increases from 0 to ∞ on y>1, so there is one root a>1. As h→0 at both p→1 and p→∞ and h>0, this is the maximum, with value ln a/p = g/a. So E z^N<∞ whenever ln z < g/a.

For arrival-order departures with W independent of later arrivals, E z^N = E°e^{λ(z−1)W}, which gives ln(1+g). This is larger than g/a. Put a = e^u with u>0 and v = e^{−u}. Then g/a = u−1+v and ln(1+g) = u + ln(u−1+2v), so the claim is u−1+2v > e^{v−1}, i.e. q(v) = −ln v − 1 + 2v − e^{v−1} > 0 on (0,1). Here q(1)=0 and q'(v) = 2 − 1/v − e^{v−1} ≤ 2 − 1/v − v < 0.

**The constant cannot be improved.** Fix g>0 and its a. Shuttle system: when the system is empty, the next arrival starts a cycle at time 0. Let A(t) count further arrivals in (0,t]. Everybody leaves at τ = inf{t: A(t) ≤ aλt − 1}. This uses no future arrivals. Write I(x)=x ln x−x+1, so λI(a)=γ.

*W has rate at least γ.* Chernoff's bound with exponent ln a gives P(τ>t) ≤ P(A(t) > aλt−1) ≤ a e^{−λI(a)t} = a e^{−γt}. So τ is finite with finite mean. The line is met between jumps, so A(τ)=aλτ−1 and the cycle has aλτ jobs, each staying at most τ. Thus E°e^{θW} ≤ E[aλτe^{θτ}]/E[aλτ] < ∞ for θ<γ.

*N has rate at most g/a.* Let a'>a and ε>0, and let P' make arrivals Poisson of rate a'λ. Then
 P(τ>t) = E'[a'^{−A(t)}e^{λ(a'−1)t}; τ>t] ≥ e^{−λt(I(a')+ε ln a')} P'(τ>t, A(t) ≤ (a'+ε)λt).
The last probability tends to P'(τ=∞)>0, since A(t)−aλt+1 starts at 1 and has positive drift under P'. As a'↓a, ε↓0, liminf t^{-1} ln P(τ>t) ≥ −γ. Before τ, the occupancy 1+A(s) exceeds aλs. With mean cycle length 1/λ+Eτ,
 (1/λ+Eτ) E z^N ≥ E∫_0^τ z^{aλs}ds, 
which is infinite if aλ ln z > γ, i.e. ln z > g/a. ∎

## 5. E N(N−1) ≤ λ²E°W² is false in general
Same shuttle with another rule. Let λ=1, m a positive integer; the shuttle leaves at time m if A(m) ≤ m, otherwise at 2m. Let C be the mean cycle length, C ≤ 1+2m. Jobs per cycle average C, and Σ(τ−t_i)² = τ²+2∫_0^τ∫_0^t A(s)ds dt. So
 C·(E N(N−1) − E°W²) = E∫_0^τ M(t)dt, M(t) = A(t)²+A(t)−2t−2∫_0^tA(s)ds.
M is a mean-zero martingale, so the part up to m contributes 0 and the rest contributes m·E[M(m); A(m)>m]. Given A(m)=n, arrival times are uniform and E[∫_0^m A]=nm/2, so the conditional mean of M(m) is n(n−m)+n−2m. For n>m this is at least m(n−m)−m. Also E(A(m)−m)^+ = m e^{−m}m^m/m! ~ √(m/2π). Hence the excess is at least (m²/(1+2m))(√(m/2π)(1+o(1)) − 1), of order m^{3/2}, while L ≤ 1+E∫_0^τ A/C ≤ 1+E∫_0^{2m}A/m = 1+2m. The excess is therefore of order at least L^{3/2}. `verify.py` evaluates it without asymptotics: excess/L^{1.5} is 0.349 at m=1000 and 10000.
So the term 2λ sd(W)√L in the square of part 2 has the right order.

## 6. Arrival rate not constant
Let arrivals have F-intensity λ(t) with mean λ and cλ ≤ λ(t) ≤ Cλ, 0<c≤1≤C (random, periodic with random phase, or depending on the state). Let f be convex with f(0)=0, Δ≥0. (1) still holds, and Fact P gives E°f(A) = E°∫_0^W λ(T+s)Δ(A(s))ds ≥ cλE°∫_0^WΔ(A(s))ds. So E f(N) ≤ c^{-1}E°f(A). With M = A−∫λ, E°M² = E°A ≤ CλE°W = CL, and A ≤ CλW + M gives
 √E N² ≤ c^{-1/2}(Cλ√E°W² + √(CL)).
For c=0.8, C=1.2 the leading factor is 1.2/√0.8 = 1.342.

*Simultaneous arrivals fail.* Batches of m at integer times (random phase), all served for time 1/m: λ=m, L=1, W=1/m, so sd(W)=0, λ sd(W)+√L = 1, but sd(N)=√(m−1), which exceeds 1 for m≥3.

*Knowledge of the next arrival fails.* If each job leaves just before the next arrival, A=0 while N=1.
