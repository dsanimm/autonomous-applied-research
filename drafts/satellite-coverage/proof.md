# Setting

The Earth is a ball of radius R centred at O. A satellite at distance r from O in unit direction x is at or above the horizon at the surface point Rp (|p|=1) exactly when x.p >= R/r. Write N=2n+3, n>=1. "Continuous n-fold coverage" means that at every time each surface point has at least n satellites at or above its horizon.

**Pattern W(n,i).** N satellites on circular orbits of one radius and one inclination i, 0<i<180 deg. Satellite k=0..N-1 has node Omega_k=2 pi k/N and argument of latitude u_k=t+2 pi n k/N. In Walker's notation this is i: N/N/F with F=n. The time t is measured in orbital phase.

Notation: c=cos(i/2), s=sin(i/2), q=tan^2(i/2). So cos i=(1-q)/(1+q), and i<=arccos(1/3)=70.5288 deg is the same as q<=1/2.

**Theorem.**
- (A) Fewer than 2n+3 satellites on circular orbits, with any radii, periods and planes, cannot give continuous n-fold coverage. (Known bound, attributed in the literature to Mozhaev and Ballard; proof included for completeness.)
- (B) If 0<i<=arccos(1/3), then at every time every open hemisphere of directions contains at least n satellites of W(n,i). Hence W(n,i) gives continuous n-fold coverage for every large enough finite orbit radius.
- (C) If arccos(1/3)<i<180 deg, then for all n>=n0(i) the pattern W(n,i) fails at every finite radius.
- (D) At i=10 deg, orbit radius 8N^3 R suffices for every n.
- (E) For every i in (0,arccos(1/3)] and n>=2, W(n,i) needs orbit radius at least N^3 R/560. Any 2n+3 satellites at a common radius, however they move, need radius at least N R/3.

# 1. Proof of (A)

Suppose at most 2n+2 satellites suffice. Add satellites on circular orbits until there are exactly 2n+2>=4. Satellite a has direction x_a(t)=A_a cos(w_a t)+B_a sin(w_a t), w_a>0.

*Some three satellites are coplanar with O at some time.* The triple product D(t)=det(x_a,x_b,x_c) is a sum of terms with frequencies +-w_a+-w_b+-w_c. It has zero long-time mean unless the largest of the three frequencies is the sum of the other two. Take four satellites with w_1>=w_2>=w_3>=w_4>0. If all four triples were exceptional, then w_1=w_2+w_3 and w_1=w_2+w_4 give w_3=w_4; w_1=w_3+w_4=2w_3 then gives w_2=w_3; and w_2=w_3+w_4=2w_3 gives w_3=0, a contradiction. So some triple has a D that is a real trigonometric sum of zero mean. Such a D is not of one strict sign: if D>0 everywhere, then since D is almost periodic and nonzero its mean is positive. So D(t0)=0 for some t0.

At t0 a plane through O contains at least three satellites. At most 2n-1 remain, so one open side of the plane has at most n-1. Let p be the unit normal to that side. The surface point Rp sees only satellites with x.p>=R/r>0, so at most n-1. Contradiction.

# 2. Reduction of (B) to counting zeros

**All satellites lie on one curve, up to sign.** With s_j=pi j/N and k=j,
 u_j = t+2 pi n j/N = t+pi j(N-3)/N = t+pi j-3s_j, Omega_j=2s_j.
Since cos u+i cos(incl) sin u = c^2 e^{iu}+s^2 e^{-iu} (here i in exponents is the imaginary unit), satellite j has
 x+iy = e^{i Omega}(c^2 e^{iu}+s^2 e^{-iu}) = (-1)^j [c^2 e^{i(t-s_j)}+s^2 e^{i(5s_j-t)}],
 z = (-1)^j sin(incl) sin(t-3s_j).
Put sigma=s_j-t/3. Then t-s_j=2t/3-sigma, 5s_j-t=5sigma+2t/3, t-3s_j=-3sigma.
For p=(p1,p2,p3) let f_j=(satellite j).p. Then f_j=(-1)^j g(s_j-t/3), where

 g(sigma)=Re[A(e^{-i sigma}+q e^{5 i sigma})]+h sin 3sigma, (1)

A=c^2 (p1-ip2) e^{2it/3}, h=-p3 sin(incl). (A,h) is nonzero because p is. Also g(sigma+pi)=-g(sigma), and f_{j+N}=f_j because N is odd.

**Weighted zeros.** For an analytic g not identically 0, with g(sigma+pi)=-g(sigma), let Z(g) be the number of zeros in a half-open interval of length pi, where a zero of odd multiplicity counts 1 and one of even multiplicity counts 2.

**Lemma 1.** If there are s_1<...<s_5<s_1+pi with (-1)^k g(s_k)>=0 for k=1..5 (or <=0 for all k), then Z(g)>=5.
Proof. Change g only in tiny disjoint neighbourhoods of those s_k where g(s_k)=0, antiperiodically, to get a continuous function with the strict sign (-1)^k at s_k. At a zero of odd multiplicity this can be done by moving the crossing slightly to one side: one sign change, weight 1. At one of even multiplicity it needs 0 or 2 sign changes: at most the weight 2. Elsewhere sign changes happen only at odd zeros. So the new function has at most Z(g) sign changes per half-period. It has strictly alternating signs at s_1,...,s_5,s_1+pi (at s_1+pi the sign is the negative of that at s_1, which continues the alternation), so at least 5. QED

**Lemma 2.** Let d>=0 and suppose at most n-1 of the N numbers f_j exceed d. Then there are integers j_1<...<j_5<j_1+N with parities alternating and f_{j_k}<=d.
Proof. Mark j '+' if f_j>d, otherwise '-'. Let P<=n-1 and M=N-P be the numbers of each. Around the cycle Z_N let a, b be the numbers of adjacent pairs ++ and --, and m the number of unlike adjacent pairs. Counting ends, 2P=2a+m and 2M=2b+m, so b-a=M-P=N-2P>=5. Take five -- pairs (e_k,e_k+1), e_1<...<e_5<e_1+N, and let j_k be the member of the k-th pair with the parity of k. Then j_k<=e_k+1<=e_{k+1}<=j_{k+1}, and equality is impossible because parities differ. Likewise j_5<=e_5+1<=e_1+N<=j_1+N, and equality is impossible because j_5-j_1 is even and N is odd. QED

So if an open hemisphere {x.p>0} held at most n-1 satellites, Lemma 2 (d=0) and f_j=(-1)^j g give five points as in Lemma 1, so Z(g)>=5. Hence (B) follows from:

**Proposition.** If 0<q<=1/2 and (A,h) is not (0,0), then Z(g)<=3.

(The covering statement: the number of satellites with x.p>0 is at least n for every p and every t; the n-th largest x.p is a continuous positive function of (p,t) on a compact set, t being periodic, so it has a positive minimum d. Radius R/d works.)

# 3. Proof of the Proposition

If A=0, g=h sin 3sigma has three simple zeros. Let A be nonzero; scale g so that |A|=1. Both g and sin 3sigma change sign under sigma->sigma+pi, so
 phi=g/sin 3sigma=Re(A Y)+h, Y=(e^{-i sigma}+q e^{5 i sigma})/sin 3sigma,
is defined on the circle R/(pi Z) except at the poles 0, pi/3, 2pi/3.

**Derivative.** From e^{ia sigma}(ia sin 3sigma-3cos 3sigma)=((a-3)/2)e^{i(a+3)sigma}-((a+3)/2)e^{i(a-3)sigma} with a=-1 and a=5,
 Y'=-Z/sin^2 3sigma, Z=(2+4q)e^{2i sigma}+e^{-4i sigma}-q e^{8 i sigma}. (2)

**The direction of Z turns once, strictly monotonically.** Let tau=2sigma, C=cos 3tau, S=sin 3tau. Then Z=e^{i tau}w with w=(2+4q)+(1-q)C-i(1+q)S. When S=0, w is 3+3q or 1+5q, both positive, so the closed curve w never meets the half-line (-infinity,0], and does not wind round 0. So as sigma runs over a period pi, arg Z=:theta grows by exactly 2pi. Also |w|^2 d theta/d tau=|w|^2+Im(conj(w)w'), and with w'=-3(1-q)S-3i(1+q)C direct expansion with S^2=1-C^2 gives
 |w|^2+Im(conj(w) w') = (1-C)(2+18q+20q^2+4qC) >= 0,
zero only at the isolated points C=1. So theta is strictly increasing. At the poles C=1, Z=3(1+q)e^{i tau}, so theta=0, 2pi/3, 4pi/3 there.

Since phi'=-Re(AZ)/sin^2 3sigma, Re(AZ)=0 at exactly two points sigma_1, sigma_2 of the circle, with opposite directions theta_2=theta_1+pi, and Re(AZ) changes sign at each. Label them so that AZ=i|Z| at sigma_1 and AZ=-i|Z| at sigma_2.

At a pole sigma_k, e^{5i sigma_k}=e^{-i sigma_k}e^{6i sigma_k}=e^{-i sigma_k}, so g(sigma_k)=(1+q)Re(A e^{-i sigma_k}); and e^{-i sigma_k}=+-e^{2i sigma_k}, so g(sigma_k)=0 if and only if Re(AZ(sigma_k))=0.

**Case 1: neither sigma_1 nor sigma_2 is a pole.** Then g is nonzero at the poles and phi is infinite there, with phi' nonzero except at sigma_1, sigma_2. Near sigma_1, Re(AZ)=-|Z| sin(theta-theta_1), so phi' goes from negative to positive: sigma_1 is a local minimum, and sigma_2 a local maximum. Pole directions are 120 deg apart and theta_2-theta_1=180 deg, so sigma_1 and sigma_2 lie in different intervals between poles. Hence:
 - interval containing sigma_1: phi tends to +infinity at both ends with minimum phi(sigma_1); zeros with weight: 0 if phi(sigma_1)>0, otherwise 2;
 - interval containing sigma_2: phi tends to -infinity at both ends with maximum phi(sigma_2); 0 if phi(sigma_2)<0, otherwise 2;
 - third interval: phi is strictly monotone between infinities, one simple zero.
 (phi'' is nonzero at sigma_1, sigma_2 since theta'>0 off the poles, so a zero there is double.)
 It remains to show phi(sigma_2)<phi(sigma_1), because then the first two cannot both give 2, and Z(g)<=3.

 Let K(sigma)=Im(conj(Z)Y)/|Z|. At sigma_1, A=i conj(Z)/|Z|, so phi(sigma_1)=h-K(sigma_1). At sigma_2, phi(sigma_2)=h+K(sigma_2). So we need K(sigma_1)+K(sigma_2)<0.

 Multiplying out and using sin 9sigma=sin 3sigma (1+2cos 6sigma), and C=cos 6sigma,
 Im(conj(Z)Y)=-(2+4q)(1-q)+1+q^2+2q(1+2C)=5q^2+4qC-1. (3)

 **Claim.** K<=((1+q)/3) cos 3theta for 0<q<=1/2, with equality only if q=1/2 and C=+-1.
 Since e^{i theta}=e^{i tau}w/|w|, cos 3theta=Re(e^{3i tau}w^3)/|w|^3, and the claim is
 ((1+q)/3)Re((C+iS)w^3)-(5q^2+4qC-1)|w|^2>=0.
 The left side is a polynomial in C and q (S occurs to even powers). Write C=1-2x, q=y/2 with x,y in [0,1]. Three halves of it is a polynomial of degree 4 in each of x, y, whose coefficients in the basis C(4,a)x^a(1-x)^(4-a) C(4,b)y^b(1-y)^(4-b) are, rows a=0..4, columns b=0..4:

 | a\b | 0 | 1 | 2 | 3 | 4 |
 |---|---|---|---|---|---|
 | 0 | 27 | 243/8 | 243/8 | 729/32 | 0 |
 | 1 | 39/2 | 441/16 | 567/16 | 2511/64 | 243/8 |
 | 2 | 38/3 | 22 | 421/12 | 399/8 | 117/2 |
 | 3 | 13/2 | 219/16 | 421/16 | 2845/64 | 483/8 |
 | 4 | 1 | 21/8 | 49/8 | 343/32 | 0 |

 All are nonnegative and only (0,4) and (4,4) vanish. Every basis function is nonnegative on the square. If y<1 then, for each x, some b=0 term is positive; if y=1 and 0<x<1 the terms a=1,2,3, b=4 are positive. So the polynomial is positive except at y=1, x in {0,1}. (For reference, in the variables X=1-C, q the polynomial is -[4q^4X^4+8q^4X^3-4q^4X^2+42q^4X+54q^4+4q^3X^4+20q^3X^3-73q^3X^2-21q^3X+135q^3+36q^2X^3-27q^2X^2-153q^2X+81q^2+41qX^2-75qX-27q-X^2+15X-27].) This proves the claim.

 As theta_2=theta_1+pi, cos 3theta_2=-cos 3theta_1, so K(sigma_1)+K(sigma_2)<=0. Equality would need C=+-1 at both points. C=1 is a pole, excluded in Case 1. C=-1 at both is impossible: those points have 3tau=pi mod 2pi, where w>0 and theta=tau, i.e. theta in {pi/3, pi, 5pi/3}, and no two of these are opposite. So the inequality is strict.

**Case 2: one of them is a pole.** Shifting sigma by pi/3 multiplies e^{-i sigma} and e^{5i sigma} by the same constant e^{-i pi/3} and changes the sign of sin 3sigma, so the form (1) is kept and we may take the pole sigma=0. Then Re A=0, and after scaling by a real constant
 g=-sin sigma+q sin 5sigma+h sin 3sigma=sin sigma . Q(cos^2 sigma), Q(y)=16q y^2+(4h-12q)y+(q-1-h), (4)
 using sin 3sigma=sin sigma(4y-1) and sin 5sigma=sin sigma(16y^2-12y+1). Here
 Q(0)=q-1-h, Q(1)=5q-1+3h, Q(0)+Q(1)/3=(8q-4)/3<=0. (5)
 If q<1/2, at least one of Q(0), Q(1) is negative, and Q is strictly convex, so Q has at most one root in [0,1], and it is simple. A root in (0,1) gives two simple zeros of g besides sigma=0; a root y=0 gives a double zero at sigma=pi/2; a root y=1 gives a triple zero at sigma=0. So Z(g)<=3. If q=1/2 the same holds unless Q(0)=Q(1)=0; then Q=8y(y-1) and g has a triple zero at 0 (weight 1) and a double zero at pi/2 (weight 2): Z(g)=3. QED

This proves (B).

# 4. Proof of (C)

Let q>1/2 and use p with Re A=0 as in (4). For h in the nonempty interval J=((1-5q)/3, q-1) we have Q(0)>0, Q(1)>0, Q(1/4)=-(1+q)<0. So Q has simple roots 0<y_1<1/4<y_2<1, and g has in one period the five simple zeros sigma=0, pi/2+-alpha, pi/2+-beta, with sin^2 alpha=y_1, sin^2 beta=y_2, 0<alpha<beta<pi/2. Any t and any h in J can be realised by a unit vector p, up to a positive factor that changes no sign and no zero. Take a=[1+(h c^2/sin i)^2]^(-1/2), |p1-ip2|=a with the phase that makes A=-i c^2 a, and p3=-h c^2 a/sin i. Then |p|^2=a^2+p3^2=1, and (1) gives c^2 a times the function in (4).

In index units j=N(sigma+t/3)/pi the zeros are, with a=N alpha/pi, b=N beta/pi and e the index position of pi/2,
 e-N/2, e-b, e-a, e+a, e+b, in increasing order.
Choose t so that e=N/2+1/4. Let m_0,...,m_4 be the integer parts. If none of the five positions is an integer and the parities of m_0,...,m_4 alternate, then no f_j is 0 and, because g alternates in sign between successive zeros and f_j=(-1)^j g, the numbers f at m_k and m_k+1 all have one common sign for all five k; choosing p or -p, all are negative. The m_k are then distinct, and every other adjacent pair of f's has unlike signs. So there are five -- pairs and no ++ pair, N-2P=5 by the count in Lemma 2, and P=n-1: an open hemisphere with only n-1 satellites, none on its boundary. So coverage fails at every finite radius.

m_0=0. The parities needed are m_1 odd, m_2 even, m_3 odd, m_4 even. Modulo 2, e is 3/4 or 7/4. For e=3/4, (a,b)=(1/2,3/2) mod 2 works: the integer parts are -1,0,1,2. For e=7/4, (a,b)=(3/2,1/2) works: 1,0,3,2. At these points the five positions all have fractional part 1/4. So in each case there is a small open box of (a,b) mod 2 around the point in which no position is an integer and the integer parts keep their parities.

It remains to see that (a,b)=(N/pi)(alpha(h),beta(h)) mod 2 enters this open set for some h in J once N is large. By Weyl's criterion it is enough that for every integer pair (k,l) not (0,0) the integral over J of exp(iN(k alpha+l beta)) dh tends to 0. alpha, beta are real-analytic in h on J. If psi=k alpha+l beta is not constant, psi' vanishes only on a countable set, so psi pushes Lebesgue measure on J to an absolutely continuous measure and the integral tends to 0 by the Riemann-Lebesgue lemma. So we only have to exclude constant psi. As h->q-1, Q(0)->0, so y_1->0 while y_2->(2q+1)/(4q), which is in (1/2,1). There dy_1/dh=-(4y_1-1)/Q'(y_1) tends to a nonzero limit, so d alpha/dh is unbounded, while d beta/dh has a finite nonzero limit. So constancy forces k=0 and then l=0. QED

# 5. Proof of (D)

Suppose d>0, and at some time t and unit vector p at most n-1 satellites have x.p>d. Write g in the variable s (s_j=pi j/N), zeta=e^{2is}. By section 2,
 g(s)=e^{-5is}P(zeta), P=b5 zeta^5+b4 zeta^4+b3 zeta^3+conj(b3)zeta^2+conj(b4)zeta+conj(b5),
 |b5|=|a|s^2/2, |b3|=|a|c^2/2, |b4|=|p3| s c, with a=p1-ip2 (s=sin(i/2) in these three).
By Lemma 2 there are five points s_k=pi j_k/N, s_1<...<s_5<s_1+pi, and a sign eta with eta(-1)^k g(s_k)<=d.

Let zeta_k=e^{2i s_k}, Sg=s_1+...+s_5, T(zeta)=prod(zeta-zeta_k)=zeta^5-e1 zeta^4+e2 zeta^3-..., R_k=g(s_k)/(16 prod_{m!=k} sin(s_k-s_m)), M_k=1/prod_{m!=k}|zeta_k-zeta_m|=1/(16 prod|sin(s_k-s_m)|). The product of sines has sign (-1)^{5-k}, so for a fixed sign eta', eta' R_k>=-d M_k for all k. Since zeta_k-zeta_m=2i sin(s_k-s_m)e^{i(s_k+s_m)}, we get P(zeta_k)/T'(zeta_k)=R_k zeta_k e^{-i Sg}.

Partial fractions: P/T=b5+sum_k R_k zeta_k e^{-iSg}/(zeta-zeta_k). At zeta=0 (T(0)=-e^{2iSg}): sum R_k=2Re(b5 e^{iSg}). Expanding at infinity, with c1=e^{-iSg} sum R_k zeta_k and c2=e^{-iSg} sum R_k zeta_k^2:
 b4=-e1 b5+c1, b3=e2 b5-e1 c1+c2, |e1|<=5, |e2|<=10.

Let D=max_k|zeta_k-zeta_1|<=2 and X=D sum|R_k|. From |R_k|<=eta' R_k+2dM_k and |sum R_k|<=2|b5|,
 X<=4|b5|+2d sum_k D M_k.
Bound D M_k: let D=|zeta_m-zeta_1|. Then k differs from one of m,1, call it v, with |zeta_k-zeta_v|>=D/2. So D M_k<=2/prod of the other three distances. The five points are distinct elements of (pi/N)Z mod pi, so the other three are at nonzero circular index distances from k. Two of these distances may be equal (one point on each side of k), but no value occurs more than twice, so their product is at least 1.1.2=2. Since |zeta_k-zeta_j|=2|sin(pi l/N)|>=4l/N for circular index distance l<=N/2, D M_k<=2/(2(4/N)^3)=N^3/64. With Y:=(5/32) d N^3,
 X<=4|b5|+Y.
Then |c1|<=|sum R_k|+X<=6|b5|+Y and |c2|<=|sum R_k|+2X<=10|b5|+2Y (as |zeta_k^2-zeta_1^2|<=2|zeta_k-zeta_1|), so
 |b4|<=11|b5|+Y, |b3|<=10|b5|+5(6|b5|+Y)+10|b5|+2Y=50|b5|+7Y.
At i=10 deg, s^2=0.0075961, c^2=0.9924039, sc=0.0868241. The second inequality gives |a|(c^2-50s^2)<=14Y, |a|<=22.86Y. The first gives |p3|sc<=5.5 s^2|a|+Y, |p3|<=22.52Y. As |a|^2+p3^2=1, 1<=|a|+|p3|<=45.4Y, so d N^3>=1/7.1>1/8. So for d=1/(8N^3) every p always has at least n satellites with x.p>d, i.e. strictly above the horizon at radius 8N^3 R. QED

# 6. Proof of (E)

*General bound.* Let N=2n+3 satellites at radius r cover n-fold and d=R/r. The cap {p: x.p>=d} is a fraction (1-d)/2 of the sphere. So N(1-d)/2>=n, d<=3/N.

*The pattern.* First let q<1/2 and n>=2. In (4) take h=(1-5q)/3, so Q(1)=0 and Q(y)=(y-1)(16q y+(4-8q)/3). Then
 |g|=|sin sigma|^3 (16q cos^2 sigma+(4-8q)/3),
so g has a triple zero at 0 and no other zero in the period, and |g|<=|sigma|^3(4+40q)/3. Choose t so that sigma=0 lies midway between samples 0 and 1. Choose the sign of p so that f_0<0, where f_0 and f_1 have equal signs (g changes sign, and so does (-1)^j). Going outwards on both sides f alternates, so f at samples -2,...,3 has signs -,+,-,-,+,- . The two positive values are at |sigma|=3pi/(2N), so they are at most
 d0=c^2|a| ((4+40q)/3)(3pi/(2N))^3, and c^2=1/(1+q), |a|<=1.
The other N-6=2n-3 samples alternate, starting and ending with +, so n-1 of them are positive. So only n-1 satellites have x.p>d0. For q<=1/2, (4+40q)/(3(1+q))<=16/3 (increasing in q), and (3pi/2)^3<104.65, so d0<558.2/N^3<560/N^3. If the radius r gave n-fold coverage with R/r>d0 we would have a contradiction, so R/r<=d0, r>=N^3 R/560. For q=1/2 the same bound follows because the largest admissible R/r, the minimum over (p,t) of the n-th largest x.p, is continuous in i. QED
