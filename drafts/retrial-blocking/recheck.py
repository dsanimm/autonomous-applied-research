"""Extra checks for README.md: the D values and the crossings quoted there. Independent of c/*.py. Exit code nonzero on failure."""
from mpmath import mp,mpf
mp.dps=90
def logLL(mu,lam,d):                   # log blocking, bisection on log x_C; x_{k-1}^d = x_k^d + mu_k (x_k - x_{k+1})/lam
    C=len(mu)
    def top(u):
        x,nx=mp.exp(u),mpf(0)
        for k in range(C,0,-1): x,nx=(x**d+mu[k-1]*(x-nx)/lam)**(mpf(1)/d),x
        return x
    lo,hi=mpf(-1),mpf(0)
    while top(lo)>1: lo*=2
    for _ in range(300):
        m=(lo+hi)/2
        if top(m)>1: hi=m
        else: lo=m
    return d*lo
def logR(mu,lam,D):
    def full(a):
        w=[mpf(1)]
        for u in mu: w.append(w[-1]*a/u)
        return w[-1]/sum(w)
    lo,hi=lam,lam*D
    for _ in range(300):
        a=(lo+hi)/2; p=full(a)
        if a*(1-p)>lam*(1-p**D): hi=a
        else: lo=a
    return D*mp.log(full(lo))
need=lambda C,d:-(-sum(d**j for j in range(1,C+1))//C)
print('least D for d=2:',{C:need(C,2) for C in (2,3,5,10)}); assert [need(C,2) for C in (2,3,5,10)]==[3,5,13,205]
loss=lambda C:[mpf(k) for k in range(1,C+1)]
def crossing(C,d,D,lo,hi):             # load/C where the two are equal, and the blocking there
    f=lambda r:logR(loss(C),C*r,D)-logLL(loss(C),C*r,d); lo,hi=mpf(lo),mpf(hi); assert f(lo)>0>f(hi)
    for _ in range(40):
        m=mp.sqrt(lo*hi)
        if f(m)>0: lo=m
        else: hi=m
    return lo,mp.exp(logLL(loss(C),C*lo,d))
r,b=crossing(3,2,3,'1e-3',2); print('C=3 d=2 D=3: load/C',mp.nstr(r,5),'blocking',mp.nstr(b,4)); assert .31<r<.32 and b<3e-4
r,b=crossing(4,2,7,'1e-16',1); print('C=4 d=2 D=7: load/C',mp.nstr(r,5),'blocking',mp.nstr(b,4)); assert b<mpf(10)**-68
# criterion, including the single-server queue with C places, at loads down to 1e-40
n=0
for C in (2,3,4,5):
    for mu in (loss(C),[mpf(1)]*C):
        for D in sorted({2,3,need(C,2)-1,need(C,2)}):
            s=[logR(mu,mu[-1]*mpf(10)**e,D)<logLL(mu,mu[-1]*mpf(10)**e,2) for e in (-40,-20,-8,-3,-1,0,1,3)]; n+=1
            assert all(s) if C*D>=sum(2**j for j in range(1,C+1)) else not any(s) if D<=2 else (not s[0] and s[-1]),(C,D,s)
print('criterion, d=2, C=2..5, two service laws:',n,'cases agree'); print('ALL OK')
