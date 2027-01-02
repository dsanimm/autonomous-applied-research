# Proof

## 0. Model and reduction
A rigid body of mass m rests on a horizontal plane. Contact pressure is a fixed axisymmetric measure on radii r in (0,R], normalised to total load 1 (write <f> for the load average of f(r)); the centre of mass is on the axis; radius of gyration k. Coulomb friction acts locally, opposite to local velocity, with a constant coefficient. Speed v>0, spin w>0, ratio x = v/w (a length), X = x^2. Time is scaled so that mu*g = 1.

For a ring of radius 1 at spin 1 and sliding speed x the mean local speed is e(X) = (1/2pi) int |x+e^{it}| dt. Put D(X) = < r e(X/r^2) >, the friction power per unit spin. The friction force F and torque T are derivatives of the power with respect to v and w, so F = 2x D'(X), T = D - 2X D'(X), and

  v' = -F,  k^2 w' = -T,  x' = F (G(X) - k^2)/(k^2 w),  **G(X) = xT/F = D/(2D') - X.**   (1)

*Facts about e.* Expanding |1+x e^{it}| = |(1+x e^{it})^{1/2}|^2 and averaging,
e(u) = sum c_n u^n for 0<=u<=1, c_n = binom(1/2,n)^2 > 0, c_0=1, c_1=1/4, c_2=1/64, and c_{n+1}/c_n = ((n-1/2)/(n+1))^2.   (2)
c_n decays like n^-3, so e and e' are continuous at u=1, and e'' has only a logarithmic (integrable) singularity there. From |x+e^{it}| = x|1+e^{it}/x|,
e(u) = sqrt(u) e(1/u).   (3)
(2) is the hypergeometric series F(-1/2,-1/2;1;u); with (3), for all u != 1,
u(1-u)e'' + e' - e/4 = 0.   (4)
Also e(1) = (1/2pi) int 2|cos(t/2)| dt = 4/pi; differentiating (3) at u=1 gives 2e'(1) = e(1)/2, so e'(1) = 1/pi.
e' > 0 everywhere (A(u)>0 below), e' is bounded, and by (3) sqrt(u) e'(u) is bounded too. So D'(X) = <e'(X/r^2)/r> has an integrand bounded by const*X^{-1/2}, uniformly in r, and D' is continuous and positive for X>0. As X->0 it tends to <1/r>/4, which may be infinite.

*The start determines the motion.* A point at radius r and angle t has local speed |v+r w e^{it}|. Let H(v,w) = < (1/2pi) int |v+r w e^{it}| dt > be the load average of that speed. H is a norm in the plane of (v,w): it is convex and homogeneous, and it vanishes only at v=w=0 because all radii are positive. It is even in v and in w, and H = w D(v^2/w^2) for w>0. Away from the origin the local speed vanishes for at most one angle on each ring, a set of measure zero. Elsewhere its derivatives in v and w are at most 1 and R in size, so by dominated convergence H is differentiable, and a differentiable convex function has a continuous gradient. For v,w>0 this gradient is (2xD', D-2XD') = (F,T). So the equations of motion are (v', k^2 w') = -grad H(v,w), and they make sense on the two axes as well. Solutions exist because the gradient is continuous. If z1=(v1,w1) and z2=(v2,w2) are two motions, then
d/dt (1/2)[(v1-v2)^2 + k^2 (w1-w2)^2] = -(z1-z2).(grad H(z1)-grad H(z2)) <= 0,
since H is convex. So two motions that agree at one moment agree from then on, up to rest. This has two consequences.
- H is even in w, so pure sliding feels no torque and stays pure sliding; likewise pure spin stays pure spin. A motion that reaches an axis before it stops, which can happen when much of the load is close to the centre, therefore stays on that axis, and its final ratio is 0 or infinity.
- If G(x0^2) = k^2, then F and T are constant along the ray v = x0 w and, by (1), a motion along this ray keeps its ratio. So a motion that reaches the ray stays on it, and no motion crosses it.

*Final ratio.* While v and w are both positive the sign of x' is the sign of G-k^2. Since x cannot cross a root of G = k^2, x is monotone in time and tends to a limit in [0,infinity]. The quantity v^2+k^2w^2 falls at rate 2(Fv+Tw) = 2H(v,w). H is a norm and all norms in the plane are equivalent, so this rate is at least const*(v^2+k^2w^2)^{1/2} and the body stops in finite time. With tau = -ln w, dx/dtau = F(G-k^2)/T. Here F and T are continuous in x, and both are positive: T = <r e(u)(1-2A(u))> with u = X/r^2, and A < 1/2 by section 1(i). If the limit x* is in (0,infinity), then the motion meets no axis before it stops and w -> 0 at the stop, so tau -> infinity, which forces G(x*^2) = k^2. Hence:

**Lemma 1.** (a) If G is strictly decreasing, then for every k all motions with v,w>0 have the same limit of v/w (0, infinity, or the one root of G=k^2). (b) If G(X1) < G(X2) for some X1<X2, then for every k^2 strictly between, motions started at x=sqrt(X1) and sqrt(X2) have different final ratios, since x decreases from the first and increases from the second.

**Lemma 2.** Where D' is absolutely continuous, G' = -(D D''+D'^2)/(2D'^2). So G is decreasing exactly where D^2 is convex in X. Strict convexity of Y = D^2 on an interval is enough for G to be strictly decreasing there, even if Y'' does not exist: G = Y/Y'-X, and for X1<X2 strict convexity gives Y(X2) < Y(X1)+(X2-X1)Y'(X2) and Y'(X1) < Y'(X2), so Y(X2)/Y'(X2) < Y(X1)/Y'(X1)+X2-X1.

**Lemma 3.** For X >= R^2, D^2 is strictly convex for every pressure other than a point at the centre. By (3), D = X^{1/2} sum c_n <r^{2n}> X^{-n}, so D^2 = X P(1/X), P a power series with coefficients p_n >= 0 and p_2 > 0. Each p_n X^{1-n} is convex and the n=2 term strictly so; the series also converges at X = R^2, so that end point is included. Likewise, if no load lies inside radius a>0, then for X < a^2 D is a power series in X with coefficients >= 0 and D'>0, so D D''+D'^2>0 and D^2 is strictly convex there. At X = a^2 the second derivative need not exist, but D^2 is continuous, so it is strictly convex on the closed interval [0,a^2].

## 1. Pressure that never decreases with radius: one final ratio
Let R=1 and let p(r) be nondecreasing on (0,1) (zero near the centre is allowed), plus possibly a ring load at r=1. **Claim: G is strictly decreasing.**

By Lemma 3 take 0<X<1. Let kappa = e'(X)/e(X), A(u) = u e'(u)/e(u).

(i) *D' >= kappa D for any pressure.* A is increasing: on (0,1) it is sum n c_n u^n / sum c_n u^n, whose derivative is a variance over u; for u>1, (3) gives A(u) = 1/2 - A(1/u). For one ring of radius r<=1, d'/d = A(X/r^2)/X >= A(X)/X = kappa. Average.

(ii) *Uniform annuli.* A nondecreasing p is a nonnegative mixture of indicator functions of (a,1), 0<=a<1. For one annulus, D_a = int_a^1 r^2 e(X/r^2)dr and
H(a) := D_a''+kappa D_a' = int_a^1 [r^{-2}e''(X/r^2) + kappa e'(X/r^2)] dr.
With u=X/r^2 the integrand is (u e''(u) + lambda e'(u))/X, lambda = kappa X = A(X) in (0,1/4). It is positive for u<1. For u>1, s=1/u, (3) gives
u e'' + lambda e' = u^{-1/2} sum_n (n-1/2)(n+1/2-lambda) c_n s^n.   (5)
The n=0 term is negative and all others are positive, so the sum increases in s and changes sign at most once. Thus, as r grows from 0 to 1 the integrand is first negative and then positive. So H rises and then falls to H(1)=0 as a goes 0 to 1, and H(a) >= min(H(0),0).

(iii) *H(0)>0.* H(0) = N(X)/e(X), N = D_0'e' + D_0''e, D_0 = int_0^1 r^2 e(X/r^2)dr. Scaling (D_0 taken over radius R is homogeneous of degree 3 in (R, X^{1/2})) gives 3D_0 - 2X D_0' = e. On (0,1) its solutions are sum c_n X^n/(3-2n) + K X^{3/2}. Here K = 0: D_0 is, up to the factor 1/(2pi), the integral over the unit disk of |y-P| with P at distance x = X^{1/2} from the centre. Split |z| with a smooth cutoff into a part supported in |z|<delta and a smooth part. For x<1-delta the first part contributes a constant and the second a smooth function of P. So D_0 is smooth in P near the centre and cannot contain x^3 = X^{3/2}. Hence D_0 = sum c_n X^n/(3-2n) on [0,1), and at X=1 by continuity. The coefficient N_m of X^m for m>=1 contains:
- one positive term, g_1 (m+1)c_{m+1} = (m+1)c_{m+1}/4, where g_n = c_n/(3-2n) is positive only for n=0,1;
- otherwise negative terms, among them (from D_0'' times c_0) -(m+2)(m+1)c_{m+2}/(2m+1) = -(m+1)c_{m+1} (m+1/2)/(2(m+2)) by (2), which is at most -(m+1)c_{m+1}/4 for m>=1, and -2c_2 m c_m < 0.
So N_m<0 for all m>=1, and N_0 = 1/16-1/32 > 0. N is therefore strictly decreasing on [0,1].
At X=1: the scaling identity gives 3D_0-2D_0' = e(1) = 4/pi; differentiating it gives D_0'-2X D_0'' = e', so D_0''(1) = (D_0'(1)-1/pi)/2. Also D_0(1) = (1/2pi) int over the unit disk of |y-P|, P on the rim, = (1/2pi) int_{-pi/2}^{pi/2} (2cos t)^3/3 dt = (1/2pi)(8/3)(4/3) = 16/(9pi). So D_0'(1) = (16/(3pi)-4/pi)/2 = 2/(3pi), D_0''(1) = -1/(6pi), and N(1) = 2/(3pi^2) - 4/(6pi^2) = 0. Hence N>0 on [0,1).

(iv) So D_a'' >= -kappa D_a' for every annulus, with strict inequality; for the rim ring D''>0. Summing, D''+kappa D' > 0, and with (i): D D''+D'^2 > D'(D'-kappa D) >= 0. Lemma 2 gives the claim. (For unbounded p the mixture still converges, as D_a'' = O(1-a) near a=1 and int(1-a)dp(a) is finite.) []

## 2. Hertz pressure (1-r^2)^{1/2}: one final ratio
Put the instantaneous centre at distance x=X^{1/2}<1. In polar coordinates about it, the chord at angle t has offset b = x cos t and half-length q, q^2 = 1-X+X cos^2 t, so D is proportional to
int_0^pi int_{-q}^{q} (s-b)^2 (q^2-s^2)^{1/2} ds dt = pi int_0^pi (q^4/8 + b^2q^2/2)dt = (pi^2/32)(4+4X-X^2/2).
Then D D''+D'^2 is proportional to (4-X)^2-(4+4X-X^2/2) = 12-12X+(3/2)X^2, which decreases on [0,1] and is 3/2 at X=1. So it is positive; Lemma 3 covers X>=1. []

## 3. Spin-or-slide criterion
As X->0, T-><r> and F/x -> <1/r>/2 (e' bounded, e'(0)=1/4; if <1/r> is infinite the limit is infinite by Fatou). As X->infinity, D = X^{1/2}(1+<r^2>/(4X)+O(X^-2)). So
G(0) = 2<r>/<1/r>, G(infinity) = <r^2>/2.
**If 4<r> < <r^2><1/r>, every k^2 in (G(0),G(infinity)) gives both outcomes:** x->0 from all small enough starting ratios, x->infinity from all large enough ones. Here x->0 for all small starts needs k^2>=G(0), and x->infinity for all large starts needs k^2<=G(infinity); so if G(0)>G(infinity) no k does this.

**The criterion can be met by loads on radii in [a,1] iff 1/a > ((1+sqrt5)/2)^4 = 6.854...** For a given mean radius M, r^2 and 1/r are convex, so both averages are largest for loads on a and 1 only: <r^2> = (1+a)M-a, <1/r> = (1+a-M)/a. The criterion becomes (1+a)M^2-(1-a+a^2)M+a(1+a) < 0. Real roots need 1-a+a^2 > 2 a^{1/2}(1+a); with y = a^{1/2}+a^{-1/2} this is y^2-2y-3>0, y>3, a^{1/2} < (3-sqrt5)/2 = ((1+sqrt5)/2)^{-2}. Conversely, for such a the quadratic is 3a^2>0 at M=a and 3a>0 at M=1 and its vertex (1-a+a^2)/(2+2a) lies in (a,1) (as a^2+3a-1<0), so admissible M exist. []

## 4. Narrow contacts: the sharp radius ratio 1/u*, about 2.22304186
Let B = u^2e''/e, C = B+A^2, U = A+C^{1/2}, L = A-C^{1/2} as functions of u=X/r^2. On (0,1), A and B are ratios of the form sum w_n c_n u^n/sum c_n u^n with w_n = n, n(n-1) nondecreasing, so A, B, C, U increase, and B>0 gives L<0. From (3), A(u)=1/2-A(1/u) and C(u)=C(1/u) [put t=u d/du, C = A^2-A+t^2e/e, and insert t^2e/e(u) = 1/4-A(1/u)+t^2e/e(1/u)]. So for u>1, L(u) = 1/2-U(1/u). In particular C>0 everywhere.

(i) *Common-point argument.* Let rings i carry p_i = w_i r_i e(u_i)>0, P = sum p_i. If one number kappa satisfies L(u_i)<=kappa<=U(u_i) for all i, i.e. (A_i-kappa)^2<=C_i, then
X^2(D D''+D'^2) = P sum p_i(C_i-A_i^2)+(sum p_iA_i)^2 >= P sum p_i(kappa^2-2kappa A_i)+(sum p_iA_i)^2 = (sum p_iA_i-kappa P)^2 >= 0,
strictly if kappa is interior to all the intervals. Such kappa exists iff the largest L is below the smallest U, a condition on pairs.

(ii) *Pairs.* Two u's below 1: L<0<U. Two above 1: L<1/2<U by duality. L at u<1 is negative, so the only real condition is L(u_j)<U(u_i) with u_i<1<u_j, i.e. U(v)+U(v')>1/2, v=u_i, v'=1/u_j, where vv' = (r_j/r_i)^2 >= a^2 if all loaded radii lie in [a,1]. As U increases, it is enough that U(v)+U(a^2/v)>1/2 for a^2<v<1.

(iii) *Failure beyond the threshold.* U increases from 0 to infinity on (0,1); let U(u*)=1/4. By (4), B=(u/4-A)/(1-u), and C=(1/4-A)^2 reduces to A(u*)=(5u*-1)/(8(1+u*)), u* = 0.449834..., **1/u* is approximately 2.22304186**. If a<u*, take rings a and 1 and X=a: u=1/a and u=a, and L(1/a)=1/2-U(a) > 1/4 > U(a), so A_2-A_1 > C_1^{1/2}+C_2^{1/2}. In p_1,p_2 the quadratic form in (i) is p_1^2C_1+p_2^2C_2+p_1p_2(C_1+C_2-(A_1-A_2)^2); with p_1C_1^{1/2}=p_2C_2^{1/2} it equals p_1p_2((C_1^{1/2}+C_2^{1/2})^2-(A_1-A_2)^2) < 0. So for every radius ratio above 1/u*, some split of load between two rings makes G increase somewhere, and Lemma 1(b) applies.

(iv) *Uniqueness up to and including the threshold.* Put t = ln u and write ' for d/dt in this item. With h = (u/4-A)/(1-u), (4) gives C = A^2+h and A' = h-A^2+A, so U = A+C^{1/2} and U'' are explicit functions of u and A. 

*Computer-assisted step.* U'' > 0 for u in [0.2437, 0.83]. This was proved in interval arithmetic (recheck.py): A is enclosed by its power series with a bounded tail and by monotonicity, the range is split into 206 cells, and the lower bound of U'' is positive on each. The same run encloses u* in [0.44983408, 0.44983410], so 1/u* lies between 2.22304178 and 2.22304189, and shows U(0.83) > 1/2. Note u*^2/0.83 > 0.2437.

Let all loaded radii lie in [a,1] with a >= u*, and let a^2 < v < 1. Then U(v)+U(a^2/v) >= U(v)+U(u*^2/v) because U increases. If v or u*^2/v exceeds 0.83, one term exceeds 1/2 and the other is positive. Otherwise both arguments are in [0.2437,0.83], where s -> U(u* e^s)+U(u* e^{-s}) is convex and even, so it is at least its value 2U(u*) = 1/2 at s=0. Equality requires a = u* and v = u*.

*General loads, directly.* By Lemma 3 take a^2 < X < 1. First, D' is absolutely continuous on [a^2,1] for every load on [a,1], however irregular. Indeed e' is absolutely continuous with derivative e'', and, substituting u = X/r^2,
int_{a^2}^1 r^{-3}|e''(X/r^2)| dX = r^{-1} int_{a^2/r^2}^{1/r^2} |e''(u)| du <= a^{-1} int_{a^2}^{1/a^2} |e''(u)| du,
which is finite because the singularity of e'' at u=1 is logarithmic. So Fubini's theorem allows the order of integration to be exchanged, D'(X2)-D'(X1) = int_{X1}^{X2} <r^{-3}e''(X/r^2)> dX, and D''(X) = <r^{-3}e''(X/r^2)> for almost every X. Also, for almost every X the radius r = X^{1/2} carries no load, since only countably many radii can carry a positive load. Fix such an X. The values u = X/r^2 run over [X, X/a^2]. For u<1, L(u)<0 and U(u) >= U(X). For u>1, U(u)>1/2 and L(u) = 1/2-U(1/u) <= 1/2-U(a^2/X). By the inequality just proved, 1/2-U(a^2/X) <= U(X), strictly except for a = u*, X = u*. Leave out that one value of X. Then there is a kappa strictly between these two numbers and strictly inside (0,1/2), and (A(u)-kappa)^2 < C(u) for every u != 1 in the range. Replace the sums in (i) by integrals against p = r e(u) dm(r), m being the load: X^2(D D''+D'^2) > (int (A-kappa) dp)^2 >= 0. So (D^2)' is absolutely continuous on [a^2,1] with a derivative that is positive almost everywhere, and D^2 is strictly convex there. With Lemma 3 on [0,a^2] and [1,infinity), and Lemma 2, G is strictly decreasing. **Any axisymmetric pressure whose loaded radii lie within a factor 1/u* (equality allowed) has one final ratio, and by (iii) this factor cannot be increased.** []

## 5. Pressures that peak at the centre
Let p>=0 be integrable on [delta,R] for every delta>0 and near r=0 satisfy one of
(a) p = p0 - b r + o(r), b>0; (b) p = b ln(1/r)+const+O(r), b>0; (c) p = b r^{-alpha}+O(1), 0<alpha<1.
**Then D^2 is strictly concave near X=0, so G increases there and a range of k just above G(0) has two final ratios.**

D' = int p(r)e'(X/r^2)dr is bounded and D(0) = int p r^2 dr>0. It remains to show D''->-infinity. D' is absolutely continuous near 0 (Fubini; e'' is locally integrable, O(u^{-3/2}) at infinity) with D'' = int p r^{-2}e''(X/r^2)dr. Radii r>delta contribute a bounded amount. On r<delta, substituting r=(X/u)^{1/2},
contribution = (1/(2X^{1/2})) int_{X/delta^2}^inf p((X/u)^{1/2}) u^{-1/2}e''(u)du.   (6)
For constant p this is D_0'' rescaled, hence bounded, so J := int_0^inf u^{-1/2}e''du = 0 and the tail from X/delta^2 is O(X^{1/2}). By (5) with lambda=0, e'' changes sign exactly once, from + to -, at some u1>1.
(a) The term -b r gives -(b/2)int_{X/delta^2}^inf e''(u)/u du = -(b/64)ln(1/X)+O(1), as e''(0)=2c_2=1/32. The o(r) part is at most any small fraction of ln(1/X)+O(1) by choosing delta.
(b) ln(1/r) = (ln u)/2-(ln X)/2. The second part contributes O(ln X). The first gives (b/(4X^{1/2}))(I+o(1)), I = int_0^inf ln(u)u^{-1/2}e''du = int ln(u/u1)u^{-1/2}e''du < 0 (using J=0 and the sign change). The O(r) part is O(ln X).
(c) The main part is (b/2)X^{-(1+alpha)/2}(I_a+o(1)), I_a = int(u^{alpha/2}-u1^{alpha/2})u^{-1/2}e''du < 0. The O(1) part is O(X^{-1/2}).
In each case D''->-infinity. []

(b) includes the pressure under a rigid cone on an elastic half-space, arccosh(R/r) = ln(1/r)+ln(2R)+O(r^2). There <r>=pi R/6, <1/r>=pi/R, so G(0)=R^2/3.

Sections 1-4 do not decide pressures that decrease outward smoothly, other than Hertz.
