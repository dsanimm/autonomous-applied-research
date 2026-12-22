# Exact worst case when precision never rises with recall
Notation. pi = P(Z=1). r(q) = precision at recall q. M = int_0^1 r = average precision (AP). sigma^2 = asymptotic variance of sqrt(n)(AP-hat - AP).
Input (Jiang, arXiv 2612.21154v1, Prop. B.1, not re-proved): pi*sigma^2 = J(r) = int r^2 - M^2 - 2M int r(1-r) + 2 int A C dq, with A(q)=int_q^1 r/q', C(q)=int_q^1 r(1-r)/q' (his form after integrating (qAC)').
Class. r nonincreasing. This holds whenever P(Z=1|S=s) is nondecreasing in s, because r is then the mean of P(Z=1|S) over scores above a falling threshold.

**Theorem.** If r is nonincreasing and 1/4 <= M <= 1, then pi*sigma^2 <= B(M) := M(5+2M)^2/16 - 3M^2. For 1/4 <= M <= 5/6 this is the exact supremum, approached as pi -> 0. Over all M the supremum is 3/8, at M=1/2.

**Lower bound.** Let r=c on (0,a), 0 afterwards (limit pi->0: top block with P(Z=1|S)=c holding a share a of the positives; the other positives mixed evenly with all remaining negatives, so P(Z=1|S) is a two-level nondecreasing function; r->0 for q>a, and J is continuous under a.e. convergence of r). Then J = a c^2 [5-4c-a(3-2c)]. With c=(5+2M)/8, a=M/c this equals B(M); a<=1 iff M<=5/6. At c=3/4, a=2/3 it is 3/8.

**Global maximum.** B'(M) = (12M^2-56M+25)/16 has roots 1/2 and 25/6, so B<=B(1/2)=3/8 on [1/4,1]. For M<1/4, Jiang's Theorem gives J <= 2M-3M^2 < 5/16.

**Upper bound.** Put t=-log q, v=r. Then A'=v, C'=v(1-v), A(0)=C(0)=0, and v is nondecreasing in t. Let c=(5+2M)/8, lam=2M-4c^2. As int_0^inf e^{-t}(v-M)dt=0, J = int_0^inf e^{-t} g dt with g(A,C,v)=v^2-2Mv(1-v)-M^2+lam(v-M)+2AC.
Along the path C >= A(1-v), because A-C = int r^2/q' <= v A (earlier values of r are at most v).
Let G(u) = u^2-2Mu(1-u)-M^2+lam(u-M)+2AC+2Au(1-u)+2Cu+4u^2(1-u) (the value of staying at precision u for ever) and phi(A,C,v)=max_{v<=u<=1} G(u). phi is nonincreasing in v, so upward moves of v never raise it. It remains to show, for every maximiser u, T := G(u)-g-v G_A-v(1-v) G_C >= 0. Then e^{-t}phi + int_0^t e^{-s}g ds is nonincreasing (phi is locally Lipschitz in A,C and grows polynomially in t), so J <= phi(0,0,v(0)) <= max_u G(u;0,0).
Identities (checked exactly in verify.py): T=(u-v)H; G'(u) = -4(3u-c)(u-c)+2A(1-2u)+2C; H-G'(u) = R := 8u(u-c)+2v(4c-2-u)+2A(u-v).
If u=v, T=0. Let u>v; show H>=0. Here 11/16<=c<=7/8.
1. u=1: G'(1)>=0 and R = 8(1-c)+2v(4c-3)+2A(1-v); the first two terms are linear in v, equal to 8(1-c)>0 and 2 at the ends. Otherwise G'(u)=0, G''(u)<=0, H=R.
2. u>=c: without the A term, R is linear in v, 8u(u-c)>=0 at v=0 and 2u(3u-2)>0 at v=u.
3. c/3<u<c: G'=0 and C>=A(1-v) give A(2u+v-2) >= 2(3u-c)(c-u) > 0. So v=2-2u+s, s>0, and v<u gives w:=3u-2>s. Without the A term R = 4w(u+1-2c)+2s(4c-2-u), where 4c-2-u>3c-2>0. If u>=2c-1, done. If u<2c-1, then c>5/6, u<3/4, w<1/4, the first term is >= -w/3 and 4c-2-u>7/12. Either s>=2w/7 and the sum is >=0, or s<2w/7 and 2A(u-v) >= 4(3u-c)(c-u)(w-s)/s > 15/16 > w/3.
4. u<=c/3: G''<=0 gives A>=4c-6u; G'=0 gives A(1-2u) <= 2(3u-c)(u-c). But (4c-6u)(1-2u)-2(3u-c)(u-c) = 4c-2c^2-6u+6u^2 >= 2c-4c^2/3 > 0. Contradiction, so no such maximiser.
Finally G'(u;0,0) = -4(3u-c)(u-c), so max over [0,1] is max(G(0),G(c)), and lam makes G(0;0,0)=G(c;0,0)=B(M). QED

## Repairs from the independent proof check (details in referee_report.md)
**Lower bound at exactly the stated AP.** For pi>0 and a0=M/c<1 the two-level family above has AP slightly above M, so it does not lie in the class for that M. Fix 0<pi<M and let the top block hold a share a of the positives. Its AP is continuous in a, equals pi at a=0 and exceeds M at a=a0, so some a_pi in (0,a0) gives AP exactly M. The part of the AP beyond a tends to 0 uniformly in a, hence a_pi -> a0, the curves converge a.e., and J -> B(M) by dominated convergence (AC <= log^2(1/q)/4). For a0=1 (M=5/6) take a=1: AP is exactly c.
**Upper bound for every monotone path.** v may increase by a singular continuous part as well as by jumps. Take v right-continuous and Phi(t)=phi(A(t),C(t),v(t)). For s<t, replacing v(t) by v(s) can only raise Phi(t), and the change of A,C contributes at most K(t-s) locally. So Phi(t)-Kt is nonincreasing and the singular part of dPhi is <= 0. At almost every t, freezing v(t) and taking a limit of maximisers gives Phi'(t) <= max over maximisers of v G_A+v(1-v) G_C <= Phi(t)-g(t), by T>=0. So e^{-t}Phi+int_0^t e^{-s}g ds is nonincreasing. Phi and g grow at most like 1+t^2, so the boundary term vanishes.
