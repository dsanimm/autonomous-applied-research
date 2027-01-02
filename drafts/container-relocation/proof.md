# Leveling is optimal for bays with at most four stacks

## 1. Model and notation
A bay has S stacks. One container is called at a time, uniformly at random among those remaining. The k containers above it are moved, one relocation each, from the top down, to other stacks; then the called container leaves. At most T containers fit in a stack. Identities of remaining containers carry no information (given any history the remaining order is uniform), so a state is the vector of stack heights h=(h_1,...,h_S), up to permutation of the stacks.

V(h) = minimum expected total number of relocations **without** a height limit (T = infinity). This needs S ≥ 2. With S = 1 there is no other stack to move to, so only bays with N ≤ 1 can be emptied, and then nothing is moved. e_i is the unit vector; |h| = sum of h_i. In writing "h+i+j" I mean h+e_i+e_j.

*Fill operator.* For a function u on vectors of heights of some set of stacks, Φu(o) = min_x u(o+x). Φ^n is the n-fold iterate (Φ^0 = identity); Φ^n u(o) is the least value of u reachable by adding n containers to o.

If a container of stack i with m containers below it is called, k = h_i-1-m relocations are made and stack i ends at height m. Write f(m | o) for f at the bay consisting of one stack of height m and the other S-1 stacks of heights o, and f_m(o) = f(m | o). Then, with N=|h|, V(0)=0 and

(1) N V(h) = Σ_i C(h_i,2) + Σ_i Σ_{m=0}^{h_i-1} Φ^{h_i-1-m} V_m (h_{-i}).

**Reduction of the height limit.** Take a bay with no stack above T. Every possible sequence of calls can be served within limit T until the bay is empty iff N ≤ (S-1)T+1. Calling the bottom container of a stack of height h_i needs h_i-1 free places in the other stacks, which have (S-1)T-(N-h_i); this is the condition N ≤ (S-1)T+1, for every nonempty stack i. (In a fuller bay some calls can still be served, for instance a top container, but not all.) When the condition holds, every relocation finds another stack with a free place, so a lowest other stack has one, and N only decreases. Hence Leveling (put each blocking container on a lowest other stack) never meets the limit, and its expected cost does not depend on T. The optimum with a limit is at least the optimum without. So it suffices to prove Leveling optimal for T = infinity.

## 2. Inequalities
Let f be a symmetric function of height vectors. Consider, with indices being distinct stacks unless said otherwise:

(D) f(z+2p)+f(z+j+k) ≥ f(z+p+j)+f(z+p+k), for all z, p∉{j,k}; j=k is allowed.

(Lip) f(h) ≤ 1 + f(h-e_a+e_b) whenever h_a ≥ 1.

(Schur) f(h) ≥ f(h-e_a+e_b) whenever h_a ≥ h_b+1.

"(·)_n" means the inequality for vectors with total n.

**Lemma 1.** Symmetry and (D) with j=k imply (Schur). *Proof.* Fix the other stacks and s=h_a+h_b; g(i)=f(height i on a, s-i on b) satisfies g(i+1)+g(i-1) ≥ 2g(i) and g(i)=g(s-i). A convex function symmetric about s/2 is nondecreasing for arguments moving away from s/2. Since s-h_a=h_b ≤ h_a-1 < h_a, h_a-1 is no farther from s/2 than h_a, so g(h_a-1) ≤ g(h_a). ∎

**Greedy filling is best.** Let f be symmetric with (Schur), and let x be a lowest stack of o. Then for every n ≥ 1 some best way of adding n containers to o puts at least one on x. *Proof.* Take a best way γ that puts none on x, and let y be a stack that receives one. After filling, y has height at least o_y+1 ≥ o_x+1, and x still has height o_x. By (Schur), moving one of the additions from y to x does not raise f. ∎ So we may put the first container on x, and then repeat the argument from o+x with n-1 containers. By induction on n, Φ^n f(o) is the value of f after adding n containers one at a time, each to a currently lowest stack, whichever way ties are broken. In particular Φf(o)=f(o+x). Only (Schur) for f is used, so this holds for any number of stacks.

**If V satisfies (Schur) for all totals, Leveling is optimal**: each V_m then satisfies (Schur) on the other stacks, so every minimum Φ^n V_m in (1) is attained by adding each container to a currently lowest stack. (With total n-1 known, this gives optimality for total n.)

**Lemma 2.** Let u be symmetric on r ≤ 3 stacks and satisfy (D). Then Φu does too; hence so does Φ^n u.
*Proof.* Let x be a lowest stack of z+2p and y a lowest stack of z+j+k. We need places x', y' with
 u(z+2p+x)+u(z+j+k+y) ≥ u(z+p+j+x')+u(z+p+k+y'), since Φu on the right is a minimum. If x=y is a possible choice, use x'=y'=x and (D) at z+x. So assume no common choice is possible.

If p is lowest in z+2p, it is lowest in z+j+k (p is lower there, the others no lower), a common choice. So x≠p.

*j≠k* (so the stacks are p,j,k). x∈{j,k}; by symmetry x=j, and y∈{p,k}.
- y=p: x'=p, y'=j makes both sides equal.
- y=k: x'=k, y'=j. With w=z+j the claim is u(w+2p)+u(w+2k) ≥ 2u(w+p+k), which is (D).

*j=k.* Stacks p, j and possibly g. As above, y≠j (if j is lowest in z+2j it is lowest in z+2p). So (x,y) is (j,p), (g,p) or (j,g).
- (j,p): x'=p, y'=j gives equality.
- (g,p): x'=p, y'=g. With w=z+p the claim is u(w+p+g)+u(w+2j) ≥ u(w+j+p)+u(w+j+g): (D) with j in the role of p.
- (j,g): x'=j, y'=g. With w=z+j the claim is u(w+2p)+u(w+j+g) ≥ u(w+p+j)+u(w+p+g): (D). ∎

## 3. Main induction
**Theorem.** For 2 ≤ S ≤ 4, V satisfies (D), (Schur) and (Lip) for every total. Hence Leveling is optimal for every bay with at most four stacks and every height limit that permits emptying.

For S=1 emptying is possible only if N ≤ 1, and nothing is ever moved, so the last sentence is trivial there. Let S be 2, 3 or 4. Totals 0 and 1: all values are 0 and the inequalities are trivial. Let N ≥ 2 and assume all three for total N-1. For each fixed m, u=V_m is a symmetric function on S-1 ≤ 3 stacks satisfying (D), because (D) for V holds with the stack of height m untouched. Put **u_n = Φ^n V_m** (m will be clear); by Lemma 2 each u_n satisfies (D), so by Lemma 1 (Schur). All uses below are at total N-1.

### 3a. (D) for total N, j≠k
Let z have total N-2, and write P,J,K for z_p,z_j,z_k, and g for the remaining stack (if S=4), G its height. Let
 R=z+2p, L=z+j+k, C1=z+p+j, C2=z+p+k.
We show N[V(R)+V(L)-V(C1)-V(C2)] ≥ 0 using (1). "Δ" denotes the combination R+L-C1-C2 of a term.

*Immediate terms.* ΔΣC(h_i,2): stack p contributes C(P+2,2)+C(P,2)-2C(P+1,2)=1; j contributes 0 (heights J, J+1, J+1, J); so does k. Total +1.

*Calls in g, m below.* All four bays have height G there, n=G-1-m. The sum is Δ of u_n on stacks p,j,k, and is ≥0 by (D).

*Calls in p, m ≤ P-1.* Put n=P-1-m ≥ 0 and o=(J,K,G). The contribution is
 u_n(o+j+k) + u_{n+2}(o) - u_{n+1}(o+j) - u_{n+1}(o+k).
Here u_{n+2}(o)=u_n(o+x+y), x lowest in o and y lowest in o+x. And u_{n+1}(o+j) ≤ u_n(o+j+x'), u_{n+1}(o+k) ≤ u_n(o+k+y') for any x',y'. Putting these bounds in place of the two subtracted terms gives a lower bound for the contribution. Below, "equality" means that this lower bound is exactly 0. It does not say that the bounds are the true minima.
- {x,y}={j,k}: take x'=k, y'=j. Equality.
- x=y=j: x'=j, y'=j. Equality. Likewise x=y=k with x'=k, y'=k.
- {x,y}={j,g}: x'=g, y'=j. Equality. Likewise {k,g} with x'=k, y'=g.
- x=y=g: x'=y'=g: u_n(o+2g)+u_n(o+j+k) ≥ u_n(o+g+j)+u_n(o+g+k) is (D).
So it is ≥0.

*Calls in j, m ≤ J-1.* Put n=J-1-m and o=(P,K,G). The heights of j in R,L,C1,C2 are J,J+1,J+1,J, so the contribution is
 u_n(o+2p) + u_{n+1}(o+k) - u_{n+1}(o+p) - u_n(o+p+k).
Let x be lowest in o+k, so u_{n+1}(o+k)=u_n(o+k+x), and u_{n+1}(o+p) ≤ u_n(o+p+x). If x=p the lower bound is 0. Otherwise it is (D) with indices p;k,x (x=k allowed). So ≥0. Calls in k, m ≤ K-1, are the same with j and k exchanged.

*Remaining calls.* In p: for R, m=P gives Φ V_P(J,K,G) and m=P+1 gives V(P+1|J,K,G); for C1, m=P gives V(P|J+1,K,G); for C2, V(P|J,K+1,G); none for L. In j (m=J): for L, V(J|P,K+1,G); for C1, V(J|P+1,K,G). In k (m=K): for L, V(K|P,J+1,G); for C2, V(K|P+1,J,G). By symmetry of V the signed sum is
 ΦV_P(J,K,G) + V(P+1,J,K,G) - V(P,J+1,K,G) - V(P,J,K+1,G) + V(P,J,K+1,G) - V(P+1,J,K,G) + V(P,J+1,K,G) - V(P+1,J,K,G)
 = ΦV_P(J,K,G) - V(P+1,J,K,G) ≥ -1,
by (Lip): V(P+1,J,K,G) ≤ 1+V(P|(J,K,G)+x) with x the minimiser in Φ.

With the immediate +1, the total is ≥0.

### 3b. (D) for total N, j=k
R=z+2p, L=z+2j, and C=z+p+j counted twice; let the other stacks (at most two) be g,g', with heights G.

*Immediate terms.* p and j contribute 1 each: +2.

*Calls in g or g'.* The heights there agree, and (D) for u_n gives ≥0.

*Calls in p, m ≤ P-1.* n=P-1-m, o=(J,G). Contribution u_n(o+2j)+u_{n+2}(o)-2u_{n+1}(o+j), with u_{n+2}(o)=u_n(o+x+y) and "equality" as before.
- x=y=j: equality on bounding each u_{n+1}(o+j) ≤ u_n(o+2j).
- {x,y}={j,g}: bound one copy by u_n(o+j+g), the other by u_n(o+2j). Equality. Same for g'.
- x,y∈{g,g'} (equal or not): bound the copies by u_n(o+j+x) and u_n(o+j+y); then it is (D) with j in the role of p.
So ≥0. *Calls in j, m ≤ J-1*: the same with p and j (and R and L) exchanged.

*Remaining calls.* In p: R gives ΦV_P(J,G)+V(P+1,J,G); each C gives V(P,J+1,G). In j: L gives ΦV_J(P,G)+V(J+1,P,G); each C gives V(J,P+1,G). The signed sum is
 [ΦV_P(J,G)-V(P,J+1,G)] + [ΦV_J(P,G)-V(J,P+1,G)].
The first bracket is ≥-1: with x the minimiser, V(P,J+1,G) ≤ 1+V(P|(J,G)+x) by (Lip) (or equality if x=j). Same for the second. So the total is ≥ 2-2 = 0.

This proves (D)_N, hence (Schur)_N by Lemma 1.

### 3c. (Lip) for total N (valid for every S, given (Schur)_N and (Lip)_{N-1})
Let h'=h-e_a+e_b, A=h_a, B=h_b. If A ≤ B+1, then h is h' with one container moved from b (height B+1) to a (height A-1 ≤ B), and (Schur)_N gives V(h) ≤ V(h'). Let A ≥ B+2, and compare (1) for h and h'. Let r be the other stacks.

- Immediate: C(A,2)+C(B,2)-C(A-1,2)-C(B+1,2) = A-1-B.
- Calls in i∉{a,b}, each m (h_i terms): let c' be the minimising final vector for h', c'=h'_{-i}+γ. From h one can reach h_{-i}+γ=c'+e_a-e_b, whose value is ≤ 1+V(c') by (Lip)_{N-1}. Difference ≤1.
- Calls in a, m ≤ A-2: from h, A-1-m containers go on (B,r); from h', A-2-m go on (B+1,r). Every result of the latter is a result of the former. Difference ≤0.
- Calls in b, m ≤ B-1: from h, B-1-m go on (A,r); from h', B-m ≥ 1 go on (A-1,r), with minimiser c'=(A-1,r)+γ. If γ uses a, c' is reachable from h: difference ≤0. Otherwise take y in γ: (A,r)+γ-y = c'+e_a-e_y is reachable, and is ≤1+V(c'). Difference ≤1.
- Left over: h with a, m=A-1: V(A-1,B,r); h' with b, m=B: V(B,A-1,r). Equal.

Sum: N[V(h)-V(h')] ≤ (A-1-B)+B+Σ_{i≠a,b}h_i = N-1-B. So V(h)-V(h') ≤ (N-1-h_b)/N < 1. ∎ (Theorem)

## 4. Extra moves do not help
Suppose moves of any top container to any other stack are also allowed at any time (cost 1 each), also before the next call is known. **Whenever V satisfies (Schur) and (Lip) (so for 2 ≤ S ≤ 4), the optimum is still V.**
*Proof.* Induct on N; the value after the retrieval is V of the heights then. Before a call, a move changes h by one transfer and by (Lip) costs at least what it gains. During a retrieval from stack i with k containers above the target, let the moves out of stack i number k+ρ, with ρ moves back onto it, and let q moves be between other stacks. The cost is k+2ρ+q. The other stacks change from o to o+α-δ with |α|=k+ρ+q, |δ|=ρ+q. Split α=α1+α2 with |α1|=k. Then o+α1 is a result of plain relocation, and o+α-δ follows from it by |δ| transfers, each lowering V by at most 1. So the plain retrieval costs at most k+V(o+α1 and m) ≤ k+ρ+q+V(final) ≤ the cost with extra moves. A height limit only removes options, and Leveling stays feasible. ∎

## 5. Five or more stacks: finite check
If Leveling's own value function satisfies (Schur) for totals ≤ n, induction on (1) shows it equals V for totals ≤ n: if the two agree for smaller totals, "Greedy filling is best" in section 2, which needs only (Schur), shows that every minimum in (1) is attained by Leveling. `verify.py big` checks this, and (Lip), in exact integers; output in `verify_big.txt`.
Where the proof stops: in Lemma 2 (j≠k, x a fourth stack g, y=p) and in "calls in p" with x≠y both outside {j,k}, one would need u(w+p+g)+u(w+j+k) ≥ u(w+p+j)+u(w+g+k) for four different stacks. This is false in general for V (e.g. S=5, w=(2,2,1,0,0), pairs {1,2},{3,4}), although (D) itself held in every case computed.
