"""Check the middle range for the unbalanced rank statistic with rational enclosures."""
from functools import lru_cache
from math import isqrt

S = 10**14
W = 100 * 2**10
M = 14


@lru_cache(None)
def weights(w, kmax):
    # Lower bound for w^j (1+w/k)^(-k) at a fixed w, valid for k <= kmax.
    if kmax:
        p, q = (kmax*W)**kmax, (kmax*W+w)**kmax
    else:
        p, q = (1024*W-w)**1024, (1024*W)**1024
    return [S*p*w**j // (q*W**j) for j in range(M+1)]


@lru_cache(None)
def counts(kmin, a, b, den):
    # Signs have empirical positive fraction in [a/den,b/den].
    def falling(x):
        out = [S]
        for i in range(M):
            out.append(out[-1]*max(0, x*kmin-i*den)//((i+1)*den*kmin))
        return out
    f, g = falling(a), falling(den-b)
    rows = []
    for n in range(M+1):
        row = [0]
        for i in range(n+1):
            row.append(row[-1]+f[i]*g[n-i])
        rows.append(row)
    return rows


def bounds(w, k, x, den):
    # Round the scaled threshold down, then take a strict integer upper cutoff.
    # Here k=0 denotes infinity, z0 = 1.959.
    h = isqrt(1959**2*w*W)//1000
    val = den*h + w*x
    if k:
        return (k*val-1)//(den*(k*W+w))
    return (val-1)//(den*W)


def certify(kmin, kmax, a, b, den, lo, hi):
    # Test the two convex inequalities at corners in w,t=1/k,positive fraction.
    top = min(bounds(w,k,2*a-den,den) for w in (lo,hi) for k in (kmin,kmax))
    bottom = -min(bounds(w,k,den-2*b,den) for w in (lo,hi) for k in (kmin,kmax))
    left, right = weights(lo,kmax), weights(hi,kmax)
    good = 0
    for n,row in enumerate(counts(kmin,a,b,den)):
        i = max(0,(n+bottom+1)//2)
        j = min(n,(n+top)//2)
        if j >= i:
            good += min(left[n],right[n]) * (row[j+1]-row[i])
    if good*1000 > 784*S**3:
        return 1
    if b-a >= 2 and 7*(b-a)*W >= den*(hi-lo):
        mid = (a+b)//2
        return (certify(kmin,kmax,a,mid,den,lo,hi) +
                certify(kmin,kmax,mid,b,den,lo,hi))
    if hi-lo >= 2:
        mid = (lo+hi)//2
        return (certify(kmin,kmax,a,b,den,lo,mid) +
                certify(kmin,kmax,a,b,den,mid,hi))
    raise ValueError((kmin,kmax,a,b,den,lo/W,hi/W,bottom,top,good/S**3))


def constants():
    from fractions import Fraction as F
    from math import factorial
    # The balanced rank checker brackets the Gaussian quantile at these endpoints.
    zlo, zhi = F(195996398, 10**8), F(195996399, 10**8)
    lo, hi = 1/zhi**2, 1/zlo**2
    def exp_minus(x, n):
        return sum((-x)**j/factorial(j) for j in range(n+1))
    def series(x):
        return sum((x*x/4)**j/factorial(j)**2 for j in range(9))
    lower = 1 - exp_minus(lo, 16)*(series(hi)+2*(hi*hi/4)**9/factorial(9)**2)
    upper = 1 - exp_minus(hi, 15)*series(lo)
    assert F(21607948,10**8) < lower < upper < F(21607950,10**8)
    assert F(26,100) < lo < hi < F(261,1000)
    assert exp_minus(F(44,100), 15)*F(122,100) > F(784,1000)
    assert F(11,5)/(F(11,5)+(zlo**2-1)**2) < F(216,1000)
    print("limiting rejection probability between 0.21607948 and 0.21607950")


def ternary(n, m, d, limit):
    """P(+1)=P(-1)=1/d. Keep X counts <=4 and Y counts <=limit."""
    from math import comb
    def cells(size, cap):
        mass = 0
        cases = []
        for k in range(cap+1):
            v = comb(size, k)*(d-2)**(cap-k)
            mass += (2**k)*v
            c = 1
            for i in range(k+1):
                cases.append((i, k-i, c*v))
                c = c*(k-i)//(i+1)
        ratio = 2*(size-cap)
        base = (cap+1)*(d-2)
        assert base > ratio
        upper = mass + ((2**cap)*v*ratio + base-ratio-1)//(base-ratio)
        return cases, upper
    xs, dx = cells(n, 4)
    ys, dy = cells(m, limit)
    N, mass = n+m, 0
    A = 3*N*(N-1)*10**16
    B = n*m*195996399**2
    for i,j,px in xs:
        ysum = 0
        for a,b,py in ys:
            u, v = i+a, j+b
            score = abs(n*(u-v)-i*(N-v)+j*(N-u))
            cube = N**3-u**3-v**3-(N-u-v)**3
            if cube and score>1 and (score-1)**2*A > B*cube:
                ysum += py
        mass += px*ysum
    return (mass*10**9)//(dx*dy)


def run():
    constants()
    finite = ternary(100, 10000, 1000, 60)
    assert finite == 147539812
    print("finite rejection lower bound in billionths", finite)
    low = 44*W//100
    small = sum(certify(k,k,l,l,k,low,min(5,k)*W)
                for k in range(1,32) for l in range((k+1)//2,k+1))
    print("fixed counts", small, flush=True)
    bands = [32,40,50,64,100,160,0]
    total = 0
    for k,j in zip(bands,bands[1:]):
        val = certify(k,j,512,1024,1024,low,5*W)
        total += val
        print(k, j, val, flush=True)
    print("larger counts and limiting Poisson cases",total)


if __name__ == "__main__":
    run()
