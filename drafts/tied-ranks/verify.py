"""Open review draft. Check arithmetic in proof.md using only the standard library.

These checks do not establish the limit arguments, priority or software behavior.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt

S = 10**14
LOW, HIGH = 5304911203000, 5304911204000   # divide by S
CUTOFF = 100000
L = 100


def alternate(term, last):
    s = sum((-1)**k*term(k) for k in range(last+1))
    q = s + (-1)**(last+1)*term(last+1)
    return min(s, q), max(s, q)


def check_z():
    # Machin's identity and the integrated Gaussian series, both alternating.
    def atan(x):
        return alternate(lambda k: F(1,(2*k+1)*x**(2*k+1)), 17)
    al, au = atan(5)
    bl, bu = atan(239)
    pi_lo, pi_hi = 16*al-4*bu, 16*au-4*bl
    def integral(z):
        return alternate(lambda k: z**(2*k+1)/(2**k*factorial(k)*(2*k+1)), 24)
    lo, hi = F(195996398,10**8), F(195996399,10**8)
    assert min(pi_lo, integral(lo)[0], integral(hi)[0]) > 0
    assert integral(lo)[1]**2 < 2*pi_lo*F(19,40)**2
    assert integral(hi)[0]**2 > 2*pi_hi*F(19,40)**2
    assert 3 < lo**2 < hi**2 < 4
    return lo, hi


def binomial_bounds():
    lo, hi = check_z()
    def cut(k,z):
        # largest j with k-2*j strictly greater than z*sqrt(k)
        return (k-1-isqrt(k*z.numerator**2)//z.denominator)//2
    # For k=1,2,3 the largest standardized deviation is sqrt(k) < z.
    up, down = [0]*4, [0]*4
    r, c, count = 0, 1, 2
    for k in range(4,CUTOFF):
        j = cut(k,lo)
        assert j == cut(k,hi)
        if k > 4:
            if j == r:
                count = 2*(count-c)
                c = c*k//(k-r)
            else:
                assert j == r+1
                next_c = c*(k-1-r)//(r+1)
                count = 2*(count+next_c)
                c += next_c
                r += 1
        assert r == j
        if k <= 220:
            assert c == comb(k,j)
            assert count == 2*sum(comb(k,d) for d in range(j+1))
        down.append((S*count) >> k)
        up.append(-((-S*count) >> k))
    assert max(up) == down[4] == S//8
    # For k>=CUTOFF, two tails and the iid Berry--Esseen constant 0.475 suffice.
    # 0.05 + 0.95 / sqrt(CUTOFF) < 0.05301.
    assert 95000**2 < 301**2*CUTOFF
    return down, up + [5301*(S//100000)]*(L+1)


def weights(a,b):
    # Finite weights for Pois(a/b), common scale L! b^L.
    return [a**j*b**(L-j)*(factorial(L)//factorial(j)) for j in range(L+1)]


def bernstein(vals, limit):
    # Bernstein coefficients of L! sum_j (limit-vals[j]) (25 t)^j / j!.
    # Each de Casteljau bisection multiplies both child rows by 2^L.
    coeff = [sum(comb(i,j)*factorial(L-j)*25**j*(limit-vals[j])
                 for j in range(i+1)) for i in range(L+1)]
    stack = [(coeff,0)]
    blocks = depth = 0
    while stack:
        row,d = stack.pop()
        if min(row) >= 0:
            blocks += 1
            depth = max(depth,d)
            continue
        assert d < 30 and row[0] >= 0 and row[-1] >= 0
        left, right = [], []
        for j in range(L+1):
            left.append(row[0] << (L-j))
            right.append(row[-1] << (L-j))
            row = [x+y for x,y in zip(row,row[1:])]
        stack.extend(((left,d+1),(right[::-1],d+1)))
    return blocks, depth


def example():
    """Bound the actual finite iid binary probability, counting all minority totals up to L."""
    total = 10000
    assert total >= 2*L and total%2 == 0
    n = total//2
    den, rare = total*10000, 243363
    common = den-rare
    lo, hi = check_z()
    good = mass = 0
    for k in range(L+1):
        ways = 0
        for x in range(k+1):
            a = abs(n*k-total*x)-1
            def reject(z):
                return (a > 0 and a*a*(total-1)*z.denominator**2 >
                        n*n*k*(total-k)*z.numerator**2)
            assert reject(lo) == reject(hi)
            if reject(hi):
                ways += comb(n,x)*comb(n,k-x)
        weight = rare**k * common**(L-k)
        good += weight*ways
        mass += weight*comb(total,k)
    rest, denom = common**(total-L), den**total
    lower = good*rest
    upper = lower + denom - mass*rest
    assert 5277056765519*denom < lower*S <= upper*S < 5277056765520*denom
    print("iid binary N", total, "scaled by", S, lower*S//denom, -(-upper*S//denom))


def conditional():
    # One low, one high. Select the largest smaller sample satisfying the cutoff.
    lo, hi = check_z()
    for N0 in (30,128,1000,10000,100000):
        def rejects(n,z):
            return N0*(N0-2)**2*z.denominator**2 > 2*n*(N0-n)*(N0-1)*z.numerator**2
        left, right = 0, N0//2
        while right-left > 1:
            mid = (left+right)//2
            if rejects(mid,hi):
                left = mid
            else:
                right = mid
        assert rejects(left,hi) and not rejects(right,lo)
        if N0 == 1000:
            assert left == 153 and F(2*left*(N0-left),N0*(N0-1)) == F(14399,55500)
        print("three values", N0, left, "exact split probability", F(2*left*(N0-left),N0*(N0-1)))


def verify():
    low, high = binomial_bounds()
    print("largest binomial tail bound", max(high), "/", S, "at k =", high.index(max(high)))
    # The relative omitted mass above L is < one unit of the rounding scale.
    w = weights(25,1)
    assert S*w[-1]*25 < sum(w)*(L+1-25)
    # If lambda >= 25, first add an independent Pois(25). The remaining
    # count simply shifts the input by an integer j >= 0.
    z = sum(w)
    largest = max((sum(x*y for x,y in zip(w,high[j:j+L+1])),j) for j in range(CUTOFF+1))
    assert largest[0] <= (HIGH-1)*z
    assert largest[1] == 0 and largest[0] <= 5302750454165*z
    print("shift cap (rounded up)", -(-largest[0]//z), "/", S, "shift", largest[1])
    intervals, depth = bernstein(high, HIGH-1)
    assert (intervals, depth) == (13, 12)
    print("Bernstein intervals and depth", intervals, depth)
    # A binary iid law with rare probability 24.3363 / population size.
    w = weights(243363,10000)
    assert sum(x*y for x,y in zip(w,low)) > (LOW+1)*sum(w)
    print("candidate Poisson supremum between", LOW, "and", HIGH, "over", S)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O or -OO so that all checks are active.")
    verify()
    example()
    conditional()
