"""Rolling GEKS–Törnqvist formulas used by the examples and scanner analysis."""
import numpy as np
NAMES=['move','window','half','mean','WISP','HASP','meanpub']

def tornqvist(V,Q):
    T=len(V); P=np.zeros((T,T)); ok=(V>0)&(Q>0)
    with np.errstate(all='ignore'): lp=np.where(ok,np.log(V/Q),0)
    for a in range(T):
        for b in range(a+1,T):
            m=ok[a]&ok[b]
            sa=V[a,m]/V[a,m].sum(); sb=V[b,m]/V[b,m].sum()
            P[a,b]=.5*((sa+sb)*(lp[b,m]-lp[a,m])).sum(); P[b,a]=-P[a,b]
    return P
def splice(P,W):
    """log index under each splice from the T x T matrix P[a,b]=log P(a->b)"""
    T=len(P); h=(W-1)//2; x={n:np.zeros(T) for n in NAMES}
    def lev(t):               # GEKS log levels in window ending t (index t-W+1..t)
        return P[t-W+1:t+1,t-W+1:t+1].mean(0)
    l0=lev(W-1)
    for n in NAMES: x[n][:W]=l0-l0[0]
    old=l0
    for t in range(W,T):
        new=lev(t); gn=new[-1]-new[:-1]     # G_t(t-m,t), position i = month t-W+1+i, lag m=W-1-i
        go=old[-1]-old[1:]                  # G_{t-1}(same month,t-1)
        d=(gn-go)[::-1]                     # d[m-1]
        x['move'][t]=x['move'][t-1]+d[0]; x['window'][t]=x['window'][t-1]+d[W-2]
        x['half'][t]=x['half'][t-1]+d[h-1]; x['mean'][t]=x['mean'][t-1]+d.mean()
        g=gn[::-1]
        x['WISP'][t]=x['WISP'][t-W+1]+g[W-2]; x['HASP'][t]=x['HASP'][t-h]+g[h-1]
        x['meanpub'][t]=np.mean([x['meanpub'][t-m]+g[m-1] for m in range(1,W)])
        old=new
    return x
