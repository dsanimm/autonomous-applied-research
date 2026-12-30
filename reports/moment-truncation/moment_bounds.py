"""Rational checks of truncation with a mean and a convex moment, without an LP package."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial


def bases(p, k):
    """Pin all but k variables to one of the two breakpoints (0, prior mass)."""
    for free in combinations(range(len(p)), k):
        pins = [(0,) if x == 0 or j in free else (0,x) for j,x in enumerate(p)]
        for x in product(*pins):
            yield free, list(x)


def direct(p, mu, moment, phi, eps):
    """Enumerate vertices for the *target law* on the interval, split at TV kinks."""
    best = None
    for k in (2,3):
        for free, x in bases(p,k):
            i,j = free[:2]
            mass = 1-sum(x)
            if mass < 0:
                continue
            m = mu-sum(t*v for t,v in enumerate(x))
            base = sum(c*v for c,v in zip(phi,x))
            for target in ({moment-eps,moment+eps} if k==3 else (None,)):
                a, b = mass, m
                if k == 3:
                    r = free[2]
                    # Subtract the line interpolating the two other free values.
                    slope = F(phi[j]-phi[i],j-i)
                    v = (target-base-a*phi[i]-slope*(b-i*a))/(phi[r]-phi[i]-slope*(r-i))
                    x[r] = v
                    a -= v
                    b -= r*v
                x[j] = F(b-i*a,j-i)
                x[i] = a-x[j]
                if min(x) < 0 or abs(sum(c*v for c,v in zip(phi,x))-moment) > eps:
                    continue
                tv = 1-sum(min(y,z) for y,z in zip(x,p))
                if best is None or tv < best:
                    best = tv
    return best


def cover(p, mu, moment, phi, eps):
    """Remove the least interior mass meeting the mean and chord constraints."""
    K = len(p)-1
    t = 1-sum(p)
    u = mu-sum(i*v for i,v in enumerate(p))
    if u > K*t:
        # Mean of discarded tail exceeds the upper endpoint.
        cost, A = list(range(K,-1,-1)), u-K*t
    else:
        cost, A = list(range(K+1)), max(0,-u)
    slope = F(phi[-1]-phi[0],K)
    h = [phi[0]+i*slope-c for i,c in enumerate(phi)]
    D = moment-sum(v*c for v,c in zip(p,phi))-phi[0]*t-u*slope
    needed = D-eps
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def feasible(y):
        return all(0 <= b <= a for a,b in zip(p,y)) and dot(cost,y)>=A and dot(h,y)>=needed
    if not eps:
        best = [F(0)]*len(p)
        for i in sorted(range(len(p)),key=h.__getitem__,reverse=True):
            if needed <= 0 or h[i] == 0:
                break
            best[i] = min(p[i],needed/h[i])
            needed -= h[i]*best[i]
        if needed > 0:
            return None
    else:
        best = None
        for count in range(3):
            for free, y in bases(p,count):
                if best is not None and sum(y) >= sum(best):
                    continue
                a = A-dot(cost,y)
                b = needed-dot(h,y)
                if count == 1:
                    i, = free
                    y[i] = max([0]+[F(z,w) for z,w in ((a,cost[i]),(b,h[i])) if w])
                if count == 2:
                    i,j = free
                    det = cost[i]*h[j]-cost[j]*h[i]
                    if not det:
                        continue
                    y[i] = (a*h[j]-b*cost[j])/det
                    y[j] = (b*cost[i]-a*h[i])/det
                if feasible(y) and (best is None or sum(y)<sum(best)):
                    best = y
        if best is None:
            return None
    x = [a-b for a,b in zip(p,best)]
    at_k = F(u+sum(i*v for i,v in enumerate(best)),K)
    x[-1] += at_k
    x[0] += t+sum(best)-at_k
    assert min(x)>=0 and sum(x)==1 and sum(i*v for i,v in enumerate(x))==mu
    assert abs(dot(x,phi)-moment)<=eps
    assert 1-sum(min(a,b) for a,b in zip(x,p))==t+sum(best)
    return t+sum(best)


def small():
    stats = {}
    for f in (lambda x:x*x, lambda x:x**4+x*x):
        for sample in combinations_with_replacement(range(-1,6),4):
            p = [F(sample.count(i),4) for i in range(5)]
            mu = F(sum(sample),4)
            moment = F(sum(map(f,sample)),4)
            phi = list(map(f,range(5)))
            for eps in (0,F(3,2),F(24)):
                a = direct(p,mu,moment,phi,eps)
                b = cover(p,mu,moment,phi,eps)
                assert a==b, (sample,eps,phi,a,b)
                k = str(eps), a is not None
                stats[k] = stats.get(k,0)+1
    print("direct vs removal", sum(stats.values()), stats)


def poisson():
    # Enclose exp(12) in a rational interval, retaining the full first two moments.
    terms = [F(12**k, factorial(k)) for k in range(81)]
    z = sum(terms)
    results = []
    for Z in (z, z+terms[-1]*F(12,81-12)):
        p = [s/Z for s in terms[:17]]
        tail = 1-sum(p)
        A = sum((16-j)*x for j,x in enumerate(p))-4
        D = sum(j*(16-j)*x for j,x in enumerate(p))-36
        # At zero variance slack remove all the mass at 8, then part at 9.
        r9 = (D-64*p[8])/63
        assert 0 < r9 < p[9]
        optimum = tail+p[8]+r9
        assert 8*p[8]+7*r9 > A
        # Budget 0.26 in induced norm, i.e., TV 0.13.
        R = F(13,100)-tail
        r7 = A-8*R
        r8 = R-r7
        assert 0 < r7 < p[7] and 0 < r8 < p[8]
        assert max((16-j)*(j+1) for j in range(17))==72
        slack = D+A-72*R
        assert slack == D-63*r7-64*r8
        results.append((2*tail,2*optimum,slack))
    for tag,values in zip(("unrestricted", "exact", "variance slack"),zip(*results)):
        print(tag, "in units of 1e-10", min(values)*10**10//1, -((-max(values)*10**10)//1))



def band():
    """Fixed bounded score, indexed by absolute vertical displacement and x."""
    scale = 10**6
    scores = [
        [-scale,-scale,-972434,-656240,805468,915457,scale,scale,scale,scale,scale,414261,-scale,-scale,-scale,scale,scale],
        [768115,scale,scale,299119,745061,scale,scale,scale,888308,scale,scale,-scale,-scale,-scale,-626710,-scale,scale],
        [scale,scale,scale,scale,scale,scale,scale,scale,scale,scale,842250,-scale,-scale,-scale,-scale,scale,scale],
        [scale,scale,scale,-scale,scale,scale,scale,23030,-844663,scale,scale,-scale,-scale,-scale,scale,scale,scale],
        [scale,scale,scale,scale,scale,scale,-scale,-scale,scale,scale,-scale,-scale,-scale,scale,scale,scale,scale],
        [scale,scale,scale,scale,scale,scale,-scale,-scale,scale,scale,-scale,-scale,scale,scale,scale,scale,scale],
    ]
    assert all(abs(v)<=scale for row in scores for v in row)
    # Keep only paths still inside the band. Count elementary choices out of 8.
    live = {(0,0):1}
    powers, exited = [], []
    for k in range(49):
        powers.append(live)
        exited.append(1-F(sum(live.values()),8**k))
        nxt = {}
        for (x,y), paths in live.items():
            for xy,mult in (((x+1,y),6), ((x,y-1),1), ((x,y+1),1)):
                if abs(xy[1]) <= 5:
                    nxt[xy] = nxt.get(xy,0) + mult*paths
        live = nxt
    u,v = F(470055,scale), F(-28026,scale)
    weights = [F(12**k,factorial(k)) for k in range(49)]
    Z = sum(weights)
    tail = weights[-1]*F(12,49-12)/Z
    folded = 2*(sum(weights[17:])/Z+tail)
    lower = []
    for period in range(17,50):  # Any longer period agrees through step 48.
        def score(x,y):
            j = x % period
            return scores[abs(y)][j] if j<=16 else scale
        r = [F(sum(n*score(x,y) for (x,y),n in power.items()),scale*8**k)
             for k,power in enumerate(powers)]
        c = max(r[k]+exited[k]-u*k-v*k*k for k in range(17))
        target = sum(w*(val-e) for w,val,e in zip(weights,r,exited))/Z-2*tail
        lower.append(target-c-u*12-v*156)
    relaxed = min(lower)-F(3,5)*abs(v)
    print("fast band",float(min(lower)),float(relaxed),float(folded))
    assert min(lower)>F(1592,10000) and relaxed>F(1424,10000)
    assert folded<F(20259,100000) and 10*relaxed>7*folded
    center_controls(powers, exited, [w/Z for w in weights], tail)


def center_controls(powers, exited, W, tail):
    """Bound the center column by combining signed weights before taking norms."""
    fold = W[:16]+[sum(W[16:])]
    free = [F(x,10000) for x in
            (13,91,34,29,58,136,257,450,665,806,1004,1417,1299,327,529,1799,1086)]
    mean = [F(x,10000) for x in
            (0,0,0,0,0,74,252,456,677,789,941,1453,1524,238,0,1902,1694)]
    assert sum(k*v for k,v in enumerate(mean)) == 12
    for name,q,upper in (("fold",fold,1512),("free",free,850),("mean",mean,1063)):
        assert len(q)==17 and min(q)>=0 and sum(q)==1
        delta = [p-(q[k] if k<17 else 0) for k,p in enumerate(W)]
        # Omitted Poisson tail for target and, only for folding, the design.
        allowance = (4 if name=="fold" else 2)*tail
        allowance += sum(abs(x)*e for x,e in zip(delta,exited))
        residual = {}
        for k,(counts,x) in enumerate(zip(powers,delta)):
            for xy,n in counts.items():
                residual[xy] = residual.get(xy,0)+x*n/8**k
        high = sum(map(abs,residual.values()))+allowance
        assert high < F(upper,10000)
        if name=="fold":
            # Compute the norm after horizontal projection for the lower bound.
            low = []
            for period in range(17,50):
                projected = {}
                for (x,y),v in residual.items():
                    xy = x%period,y
                    projected[xy] = projected.get(xy,0)+v
                low.append(sum(map(abs,projected.values()))-allowance)
            assert min(low)>F(1468,10000)
            print("center fold lower",float(min(low)))
        print("center",name,"upper",float(high))


if __name__ == "__main__":
    small()
    poisson()
    band()
