# Setting

X_0, X_1, ... is a stationary reversible Markov chain with stationary law pi (finite or countable state space; the argument uses nothing else) and real label w. "X_0 is an eps-outlier among X_0..X_k" means #{0<=i<=k : w(X_i) <= w(X_0)} <= eps(k+1). Put m = floor(eps(k+1)) and let p be the outlier probability. If m=0 then p=0, so take 1<=m<=k+1.

**Ties.** Give every time index an independent uniform mark V_t. The pair (X_t,V_t) is again a stationary reversible chain. Order pairs by w, then by the mark. There are almost surely no ties, and a pair below (X_0,V_0) has w(X_i)<=w(X_0). So p <= q := P(at most m-1 of X_1..X_k lie below X_0) in the new order. Below, "label" means this tie-free label and states include marks. Conditional laws of a label at another time are atomless.

For a state x let A_j(x) = P_x(at most m-1 of X_1..X_j lie below x). It is nonincreasing in j, and q = E A_k(X_0).

# Theorem 1

Let k>=2, l = floor(k/2), kappa = 97/1000. Then

  p^2 <= ( m - 2/3 - kappa*floor(m/3) ) / l.      (1)

## Step 1: a path in five pieces

Take a stationary path of 3l+2 nodes, in order: a block **a** of l nodes, a node c, a block **S** of l nodes, a node c', a block **b** of l nodes. For v in S let F(v), F'(v) be the numbers of nodes of S below v lying between c and v, and between v and c'. Let G_a(h), G_b(h) be the numbers of nodes of a, b with label below h. Call v *good* if

  F(v)+G_a(h_v) <= m-1 and F'(v)+G_b(h_v) <= m-1   (h_v = label of v).

Let N be the number of good v. If v is the i-th node of S from c, the part of the path on the c side has i+l <= 2l <= k nodes, and the other side has 2l+1-i <= k nodes. By reversibility and the Markov property, given v the two sides are independent and each is distributed as the chain started at v. Ignoring c and c' only lowers counts. Hence P(v good) >= E[A_{i+l}(v) A_{2l+1-i}(v)] >= E[A_k(v)^2] >= q^2, and

  l q^2 <= E N.      (2)

**Exchangeability.** Given c, the block a and the block S (both read outwards from c) are independent with the same law. The same holds for b and S given c'. Given S, c, c' the blocks a and b are independent; a depends on them only through c, b only through c'.

Let v_n be the node of S with the n-th smallest label in S, h_n its label, a_n and b_n the n-th smallest labels in a and b (1<=n<=l). Let s_n = P(v_n good), and s_n = 0 for n>l. Since F(v_n)+F'(v_n) = n-1 and good nodes have F,F' <= m-1, s_n=0 for n>=2m. So E N = s_1+...+s_{2m-1}.

For n<=l let U_n = P(a_n > h_n | S,c,c') and U'_n = P(b_n > h_n | S,c,c'). Given c, a_n and h_n are independent with the same atomless law, so **U_n is uniform on [0,1]**. The same holds for U'_n. Nothing is assumed about their joint law.

## Step 2: bounds at one height

(a) *n = m.* If v_m is good then G_a(h_m) <= m-1-F = F' <= m-1, so a_m > h_m; likewise b_m > h_m. So s_m <= E[U_m U'_m] <= 1/3 by Cauchy-Schwarz (E U^2 = 1/3).

(b) *2m/3 <= n <= m-1, n<=l.* Write F,F' for the values at v_n. If m-1-F >= n and m-1-F' >= n, then 2m-2-(n-1) >= 2n, i.e. 3n <= 2m-1, which is false. So, given S, either m-1-F <= n-1, and goodness forces G_a(h_n) <= n-1, i.e. a_n>h_n; or the same holds with F', b. Hence P(v_n good | S,c,c') <= max(U_n,U'_n).

(c) *Pairing n with n' = 2m-n, 1<=n<=m-1.* First suppose 2m-1 <= 2l. Let M_a be the number of nodes of S among the 2m-1 smallest labels of a and S together. By exchangeability M_a and 2m-1-M_a have the same law, so P(M_a>=n) = 1-P(M_a>=n'). If v_n is good (any n), its rank in a and S together is n+G_a(h_n) <= (F+F'+1)+(m-1-F) = m+F' <= 2m-1, so M_a >= n. Define M_b likewise. Let x = P(M_a>=n' | S,c,c'), y = P(M_b>=n' | S,c,c'). Then

  s_n <= 1-E x,  s_n <= 1-E y,  s_{n'} <= E[xy]      (3)

(the last by conditional independence). If n'<=l, then M_a>=n' means G_a(h_{n'}) <= 2m-1-n' = n-1. As h_{n'}>h_n this implies G_a(h_n)<=n-1, i.e. a_n>h_n. So 0<=x<=U_n and 0<=y<=U'_n. If n'>l then x=y=0 and s_{n'}=0.
If 2m-1 > 2l, then n+n' = 2m >= 2l+2, so n'>l (as n<n') and s_{n'}=0. In that case (3) holds with x=y=0.

Consequences. For every n<=m-1: s_n+s_{n'} <= 1-E x+E[xy] <= 1.
For 2m/3<=n<=m-1 and n<=l, take lambda = 9/25 and combine (b) with (3):
s_n+s_{n'} <= E[ xy + (1-lambda)max(U,U') + lambda(1-(x+y)/2) ], with 0<=x<=U, 0<=y<=U'.
For fixed U,U' the expression xy-lambda(x+y)/2 is affine in x and in y, so its maximum is at a vertex: the values are 0, -lambda U/2, -lambda U'/2, UU'-lambda(U+U')/2. So

  s_n+s_{n'} <= 1 - E Phi(U,U'), Phi(u,v) = (1-lambda)(1-max(u,v)) - ( uv - lambda(u+v)/2 )_+ .      (4)

(If n>l then s_n=s_{n'}=0 and the pair contributes 0 <= 1-kappa.)

## Step 3: E Phi(U,U') >= kappa for every coupling of two uniforms

The file alpha.txt lists 41 rationals, the values of a function alpha at 0,1/40,...,1, extended linearly in between. Exact rational arithmetic (verify.py, part 1) checks alpha(u)+alpha(v) <= Phi(u,v) at all grid pairs, and 2*integral(alpha) = 0.0972126... >= 97/1000. The inequality then holds on the whole square: for fixed v, u -> 1-max(u,v) is concave and u -> (uv-lambda(u+v)/2)_+ is convex (positive part of an affine function), so Phi is concave in u, and likewise in v. On one grid cell alpha(u)+alpha(v) is affine in each variable, so Phi(u,v)-alpha(u)-alpha(v) is concave in each variable separately, and its minimum over the cell is at a vertex. Taking expectations, E Phi(U,U') >= E alpha(U)+E alpha(U') = 2*integral(alpha) >= kappa.

## Step 4: sum

There are m-1 pairs, each contributing at most 1. The m-ceil(2m/3) = floor(m/3) pairs with n>=2m/3 contribute at most 1-kappa. The middle term is at most 1/3. So E N <= m-1+1/3-kappa*floor(m/3), and (2) gives (1). QED

# Corollaries

Two elementary bounds: p<=1, and p^2 <= (2m-1)/(k+1) (*). For (*), take a stationary path of k+1 nodes; the node at position j has at most m-1 lower nodes on each side with probability >= E A_j A_{k-j} >= q^2, and then it is among the 2m-1 lowest. This is the original argument with the exact count.

(*) is equation (5) of Chikina, Frieze and Pegden (2017), whose l is m-1.

**Strict extreme (m=1).** p <= ( 3 floor(k/2) )^(-1/2). Here (*) gives (k+1)^(-1/2). The ratio of the two bounds on p^2 is 3 floor(k/2)/(k+1). It is 1 at k=2 and k=5 and 3/4 at k=3. For even k it is 3k/(2k+2), which exceeds 1 exactly for k>2; for odd k it is 3(k-1)/(2k+2), which exceeds 1 exactly for k>5. So the new bound is better at k=4 and for all k>=6, and the gain in p tends to sqrt(3/2).

Put eps0 = m/(k+1) <= eps, theta = 1-kappa/3, c = (2-2kappa)/3 = 0.602. As floor(m/3) >= (m-2)/3, (1) gives p^2 <= (theta m - c)/floor(k/2) <= 2(theta m - c)/(k-1).

**Small eps.** 2(theta m-c)/(k-1) <= 2 theta m/(k+1) is equivalent to 2 theta m <= c(k+1), i.e. eps0 <= c/(2 theta) = 0.3110... So for eps <= 0.31 and every k, p <= sqrt(2 theta eps), and sqrt(2 theta) = 1.39116 < 1.392. (For k=1, eps<=0.31 gives m=0.)

**All eps, k.** p <= 1.401 sqrt(eps). If eps0 >= 1/(2 theta), use p<=1. Otherwise
p^2/eps0 <= 2(k+1)/(k-1) * (theta - c/m) = 2 theta + (4 theta - 2c/eps0)/(k-1) <= 2 theta + 4 theta(1-c)/(k-1),
which for k>100 is at most 1.9508 < 1.401^2 = 1.9628. For k<=100 the minimum of 1, (*) and (1) was compared with 1.401^2 eps0 for all m in exact arithmetic (verify.py, part 2; the largest ratio is 1.96154 at k=53, m=26).

# Theorem 2 (random length)

Let T be independent of the whole path, with P(T=n)=(1-z)z^n for n>=0 and a fixed 0<=z<1, and let R be the number of i in 1..T with w(X_i)<=w(X_0). For fixed 0<=u<=1 (with 0^0=1), E u^R <= sqrt((1-z)/(1-zu)), and for each z and u finite reversible chains come arbitrarily close to equality.

*Proof.* Replace R by the smaller tie-free count R_n at length n. Let f(x) = sum_n z^n E_x u^{R_n}. Split a stationary path of n+1 nodes at node j. The two sides are independent given X_j and the numbers of lower nodes add to rank-1. So E f(X)^2 = sum_n z^n E sum_{j=0}^n u^{rank_j-1} = sum_n z^n (1+u+...+u^n) = 1/((1-z)(1-zu)). Jensen gives E f <= ((1-z)(1-zu))^(-1/2); multiply by 1-z.

*Equality is approached.* Jensen is an equality when f does not depend on x, as for a random walk on the line with symmetric continuous steps. That walk has no stationary law, so we use finite chains that imitate it. Take independent steps uniform on [-1,1] and round each towards 0 to a multiple of 1/d; the rounded step is still symmetric. Let the chain walk with these steps on the grid of mesh 1/d on a circle of integer circumference L, from a uniform start, and label each grid point by its position in [0,L). It is finite, stationary and reversible. Fix n.
- For L>2n, the walk can cross the point 0 of the circle within n steps only if it starts within distance n of it, which has probability at most about 2n/L (at most (2n+1/d)/L on the grid). Otherwise "X_i lies below X_0" means that the i-th partial sum of the steps is negative.
- As d grows, the rounded partial sums converge to the unrounded ones. Those are almost surely nonzero, so for i<=n all signs converge almost surely, and ties disappear in the limit.

So for each n, as d and then L grow, E_x u^{R_n} tends to a number g_n that is the same for all starts x outside a set of probability tending to 0. The terms of f beyond length n add up to at most z^(n+1)/(1-z), so f(X) converges in probability to the constant g = sum_n z^n g_n, and f is bounded by 1/(1-z). The exact identity above holds for each of these chains, so g^2 = lim E f(X)^2 = 1/((1-z)(1-zu)). Hence (1-z) E f(X) tends to sqrt((1-z)/(1-zu)). Since ties disappear, so does the difference between R and its tie-free version. QED

*Independence of T is needed.* Let the chain alternate deterministically between a low and a high label, with a fair random start. Put T=0 when it starts high, and P(T=n)=2^(-n) for n>=1 when it starts low. Then T has the law above with z=1/2, but is not independent of the path. For u=0, E u^R = P(R=0) = 1/2+(1/2)(1/2) = 3/4, above the bound 1/sqrt(2).

So u^R sqrt((1-zu)/(1-z)) has mean at most 1 under the null, for u fixed in advance.

# Examples

**The walk is not extremal for fixed k.** Two blocks L,H of equal size, labels in L below those in H and all distinct, each step to a uniform state of the other block, block size tending to infinity. Take k=4, m=3. From L: X_1,X_3 are in H, so at most 2 lower: probability 1. From H: X_1,X_3 are lower, so we need neither of X_2,X_4 lower: probability 1/3. So p -> (1+1/3)/2 = 2/3, above the symmetric continuous walk's value 146/256 = 0.5703.

**Nor for the random-length tail.** In the same chain with z=1/2, P(R<=1) exceeds the walk's value by 0.0104 (verify.py, part 6). From L the number below is uniform on {0..e}, from H it is n-e plus such a uniform variable, where e=floor(n/2).

**No constant below 1 works for all eps<=1**, since p=1 at eps=1. Leaving out eps=1 does not help: take independent uniform draws from (k+1)^4 distinct labels and eps=k/(k+1). Two of the k+1 draws agree with probability O(k^(-2)), and without ties X_0 is an outlier unless it is the largest, so p = k/(k+1)+O(k^(-2)) and p/sqrt(eps) tends to 1.

**For small eps no constant below 2/pi works.** For a random walk with symmetric continuous steps, P(at most m-1 of X_1..X_k lie below X_0) = sum_{r<m} u_r u_{k-r}, u_r = C(2r,r)/4^r. With m=floor(eps(k+1)) and k to infinity this tends to (2/pi) arcsin(sqrt(eps)) >= (2/pi) sqrt(eps) (arcsine law). Walks with bounded steps on circles of growing length, labelled by position, are stationary reversible chains in which, for fixed k, this probability is approached; the same holds for fine finite grids on those circles. This is a continuous-step version of the example in section S6 of the 2017 paper.
