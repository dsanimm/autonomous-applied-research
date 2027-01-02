# Setting

Hot streams i have film coefficient h_i, cold streams j have h_j; write a_i = 1/h_i and b_j = 1/h_j. Utilities are included as streams, so the hot and cold duties balance at total Q. Coefficients and heat capacities are constant along a stream; exchangers are single-pass counter-current; wall resistance and fouling are either zero or included in the film terms.

T(H) and t(H), 0 <= H <= Q, are the hot and cold composite curves listed from hottest to coldest (both non-increasing). D(H) = T(H) - t(H) is the vertical difference, assumed positive, and Dmin is its minimum. Let a(H), b(H) be the duty-weighted mean resistances of the hot and cold streams present at H. Inside an enthalpy interval the Bath formula sums (1/LMTD)(sum q_i/h_i + sum q_j/h_j), which is the integral

    B = int_0^Q [a(H) + b(H)] / D(H) dH.

An area element passing heat dq from hot stream i at temperature x to cold stream j at temperature y has area (a_i + b_j) dq/(x - y). The true minimum area M is therefore the infimum of int (a_i + b_j)/(x - y) dP over all couplings P of the hot heat (labelled i, x) with the cold heat (labelled j, y) that have x > y. No lower limit on the approach x - y, other than being positive, is imposed.

Notation: Tmax and tmin are the hottest hot and coldest cold temperatures, R = Tmax - tmin, L = R/Dmin >= 1 ("lambda"). a1, a2 (b1, b2) are the smallest and largest hot (cold) resistances, and r is the ratio of the largest to smallest resistance over all streams, which equals the ratio of the largest to smallest film coefficient.

**Fact 0.** (i) M <= B. (ii) If all a_i = alpha and all b_j = beta, then M = B = (alpha + beta) int dH/D.
Proof. (i) At each H couple the hot streams present with the cold streams present in proportion to their shares. This is a coupling and its area is B. (ii) The cost is (alpha + beta) f(x - y) with f(z) = 1/z for z > 0 and infinity otherwise, a convex function. For x >= x' and y >= y' convexity gives f(x-y) + f(x'-y') <= f(x-y') + f(x'-y), because x-y and x'-y' lie between x'-y and x-y' and have the same sum. So the order-preserving coupling, which pairs T(H) with t(H), is optimal (standard one-dimensional optimal transport). QED

# Theorem 1 (a lower bound on the true area from the stream table)

    M >= C := (a1 + b1) int dH/D + int (a(H) - a1)/(T(H) - tmin) dH + int (b(H) - b1)/(Tmax - t(H)) dH.

Proof. For any coupling, split (a_i + b_j)/(x - y) = (a1 + b1)/(x - y) + (a_i - a1)/(x - y) + (b_j - b1)/(x - y). The first part integrates to at least (a1 + b1) int dH/D by Fact 0(ii). In the second, x - y <= x - tmin and a_i - a1 >= 0; the integral of the result depends only on the hot heat and equals the second term of C. The third is treated the same way with x - y <= Tmax - y. QED

The same proof gives M >= C' with a1 and b1 both replaced by the smallest resistance over all streams.

# Theorem 2 (coefficient spread only)

(a) B/M <= S := (a2 + b2)/(a1 + b1) <= r.
(b) For given a1, a2, b1, b2 the constant S cannot be lowered. In particular the supremum of B/M over all stream sets with coefficient ratio r is exactly r.

Proof. (a) B <= (a2 + b2) int dH/D, and M >= (a1 + b1) int dH/D because resistances are at least a1, b1 (Fact 0(ii)). S <= r since a2 <= r a1 and b2 <= r b1. (b) Take three hot and three cold isothermal streams of unit duty. Fix a small e > 0 and U > 1:
hot: H1 at U - 1 (resistance a1), A at e (a2), K at -e (a1);
cold: E at -1 + e (b1), C at -1 - e (b2), Z at -e - U (b1).
Ranked by temperature the vertical pairs are H1-E (difference U - e), A-C (1 + 2e), K-Z (U). So B >= (a2 + b2)/(1 + 2e).
The pairs H1-C (U + e), A-Z (U + 2e), K-E (1 - 2e) are feasible, so M <= (a1 + b2)/(U + e) + (a2 + b1)/(U + 2e) + (a1 + b1)/(1 - 2e).
Letting e -> 0 and then U -> infinity gives B/M -> at least S. With a2/a1 = b2/b1 = r, S = r. Streams of small positive temperature span behave the same way by continuity. QED

# Theorem 3 (coefficient spread and temperature range together)

Let r > 1 and

    G(r, L) = (r+1) L / (2L + r - 1)   if L <= r,
    G(r, L) = r (L+1) / (L + 2r - 1)   if L >= r.

Then B/M <= G(r, L) < r for every stream set.

Proof. Scale resistances so that the smallest is 1, so all lie in [1, r]. By the last remark after Theorem 1,
M >= int { 2/D + (a-1)/p + (b-1)/q } dH, with p = T(H) - tmin, q = Tmax - t(H).
Here p + q = R + D and 0 < p <= R, 0 < q <= R. It suffices to show, for each H,

    a + b <= G { 2 + (a-1) D/p + (b-1) D/q }.      (*)

For fixed D, p, q both sides are affine in a and in b, so only the corners a, b in {1, r} need checking. Let G1 = (r+1)L/(2L+r-1), G2 = r(L+1)/(L+2r-1).
- (1,1): 2 <= 2G holds if G >= 1. G1 >= 1 is (r-1)(L-1) >= 0.
- (r,1) and (1,r): D/p >= Dmin/R = 1/L, so the brace is at least 2 + (r-1)/L = (r+1)/G1. (*) holds if G >= G1.
- (r,r): 1/p + 1/q >= 4/(p+q) = 4/(R+D), and 4D/(R+D) increases with D, so it is at least 4/(L+1). The brace is at least 2 + 4(r-1)/(L+1) = 2r/G2. (*) holds if G >= G2.
So B/M <= max(G1, G2). Cross-multiplying, G2 - G1 has the sign of
r(L+1)(2L+r-1) - (r+1)L(L+2r-1) = (r-1)(L-1)(L-r),
so the maximum is G1 for L <= r and G2 for L >= r. Finally G1 < (r+1)/2 < r, and G2 < r because L + 1 < L + 2r - 1. QED

# Theorem 4 (how nearly the bound is reached)

Let F3 = (r(L+1) + 4)/(L + 2r + 3) and F4 = ((r+1)L + 1)/(2L + r). For every r > 1, L > 1 there are stream sets with ratio r and range L' -> L whose B/M has limit at least F3, and others with limit at least F4. Moreover G <= 1.05 F4 for L <= r and G <= 1.15 F3 for L >= r.

Proof. Set Dmin -> 1.
F3: the set of Theorem 2(b) with a1 = b1 = 1, a2 = b2 = r, U = (L+1)/2. The range is (U-1) - (-e-U) = 2U - 1 + e -> L, and the smallest vertical difference tends to 1 (if U > 1). B -> 2r + 4/U and M has upper limit at most 2(r+1)/U + 2. The quotient is (r + 2/U)/(1 + (r+1)/U) = (r(L+1) + 4)/(L + 1 + 2(r+1)) = F3.
F4: hot: A at L + e (resistance r), K at L - e (1), N at 1 (1). Cold: E at L - 1 (1), X at e (1), Y at -e (r). Vertical pairs A-E, K-X, N-Y have differences 1+e, L-2e, 1+e, so B -> 2(r+1) + 2/L. The pairs A-Y (L+2e), K-E (1-e), N-X (1-e) give M with upper limit at most 2r/L + 4. The quotient is ((r+1)L + 1)/(r + 2L) = F4. The range is L + 2e.

Gap, L <= r. Put N = (r+1)L and P = 2L + r - 1, so G = N/P and F4 = (N+1)/(P+1). Since (r+1) + 2L = P + 2, the arithmetic-geometric mean inequality gives N <= (P+2)^2/8. G <= c F4 means (c-1)P + cP/N >= 1, which follows from (c-1)P + 8cP/(P+2)^2 >= 1. With c = 1.05 and s = P + 2 = 2L + r + 1 >= 4 this is 0.05 s^3 - 1.1 s^2 + 8.4 s - 16.8 >= 0. At s = 4 it is 2.4. Its derivative 0.15 s^2 - 2.2 s + 8.4 has discriminant 4.84 - 5.04 < 0, so the cubic increases and stays positive. Hence **G <= 1.05 F4**.

Gap, L >= r. Put N = r(L+1), P = L + 2r - 1, so G = N/P, F3 = (N+4)/(P+4), and again N <= (P+2)^2/8. G <= 1.15 F3 means 0.15 P + 4.6 P/N >= 4, which follows from 0.15 P + 36.8 P/(P+2)^2 >= 4. With s = P + 2 >= 4 this is g(s) = 0.15 s^3 - 4.3 s^2 + 36.8 s - 73.6 >= 0. g(4) = 14.4, and g' = 0.45 s^2 - 8.6 s + 36.8 has roots 6.47 and 12.64, so the minimum for s >= 4 is min(g(4), g(12.64)), and g(12.64) > 7. Hence **G <= 1.15 F3**. QED

So the exact worst case W(r, L) satisfies max(F3, F4) <= W(r, L) <= G(r, L), a factor of at most 1.05 for L <= r and 1.15 for L >= r.

# Consequences for the 10% rule

- Guaranteed: B <= 1.1 M whenever G(r, L) <= 1.1. For r = 10 this needs L <= 1.125 (from 11L <= 1.1(2L + 9)). For L = 30 it needs r <= 31.9/28.8 = 1.107.
- Not guaranteed: for r = 10 it can fail once L > 10/8.8 = 1.136 (F4 > 1.1); for L = 30 it can fail once r > 32.3/28.8 = 1.122 (F3 > 1.1).

# Remark on the approach temperature

The stream sets in Theorems 2(b) and 4 use matches whose difference is below Dmin by an amount that can be made as small as desired but is not zero. If every exchanger must respect an approach equal to Dmin exactly, the upper bounds still hold (M can only grow), but the lower-side examples are not proved.
