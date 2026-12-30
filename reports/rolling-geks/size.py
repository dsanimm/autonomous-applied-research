"""Closed-form drift for the two-product cosine pattern; per-year percentages; month-lane check."""
import numpy as np
def tq(lp,s):
    c=lp@s.T; d=np.diag(c); return .5*(c.T-d[:,None]+d[None,:]-c)
def pattern(L,a=.2,b=.1,phi=np.pi/2):
    t=np.arange(L); w=2*np.pi/L
    x=a*np.cos(w*t); s=.5-b*np.cos(w*t-phi)
    return np.c_[x,0*x],np.c_[s,1-s]
def S(P,j): L=len(P); return sum(P[(t-j)%L,t] for t in range(L))
def drift(P,W):
    L=len(P); h=(W-1)//2 or 1; f=lambda m:(S(P,m)+S(P,W-m))/W
    return dict(move=f(1),half=f(h),mean=2/(W*(W-1))*sum(S(P,j) for j in range(1,W)),chain=S(P,1))
if __name__=='__main__':
    for lab,ph in (('quarter-cycle lag',lambda L:np.pi/2),('one-month lag',lambda L:2*np.pi/L)):
        print(lab)
        for W in (13,25):
            for L in (3,4,5,6,8,12,18,24,26,36,50,60):
                r=drift(tq(*pattern(L,phi=ph(L))),W)
                print(W,L,' '.join(f'{k}={100*v*12/L:+.3f}' for k,v in r.items()))
    # lanes: does the published half/window splice let calendar months separate?
    def lanes(P,W,m):
        L=len(P); n=L//np.gcd(m,L); G=lambda a,b,t:np.mean([P[a%L,k%L]+P[k%L,b%L] for k in range(t-W+1,t+1)])
        return np.array([sum(G(t-i*m-m,t-i*m,t-i*m) for i in range(n))/(n*m) for t in range(np.gcd(m,L))])*1200
    for W,m,L in ((13,12,24),(13,6,24),(13,6,12),(25,12,12),(25,12,24),(25,12,36),(25,24,48),(25,12,8),(25,12,48)):
        P=tq(*pattern(L)); l=lanes(P,W,m); rng=np.random.default_rng(0)
        l2=lanes(tq(rng.normal(0,.2,(L,2)),rng.dirichlet([5,5],L)),W,m)
        print('lanes W',W,'m',m,'L',L,'%/yr min max: cosine',l.min().round(4),l.max().round(4),'random',l2.min().round(4),l2.max().round(4))
