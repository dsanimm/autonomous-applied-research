"""Re-checks the claim by brute force: builds each spliced index from its definition and compares with the formulas.
Independent of the proof's algebra. Exit code 1 on failure. About 10-30 s."""
import sys,numpy as np
from scan import splice,NAMES
from size import tq,pattern,S,drift
bad=0
def check(name,ok):
    global bad; bad+=not ok; print('ok  ' if ok else 'FAIL',name,flush=True)
def tile(P,T): i=np.arange(T)%len(P); return P[np.ix_(i,i)]
def rnd(rng,L,n): return tq(rng.normal(0,.3,(L,n)),rng.dirichlet(np.ones(n),L))
rng=np.random.default_rng(7)
# 1 identity (1) on non-repeating data, also movement-window bound
e=0;w=0
for W in (2,3,4,13,25):
    lp=rng.normal(0,.3,(80,5)); P=tq(lp,rng.dirichlet(np.ones(5),80)); x=splice(P,W); R=abs(P).max()
    F=lambda t:P[t-W+1:t+1,t].sum()
    for n,m in (('move',1),('window',W-1),('half',max((W-1)//2,1))):
        if n=='half' and W==2: continue
        for t in range(W,80): e=max(e,abs(W*(x[n][t]-x[n][t-1])-(P[t-m,t]+P[t-W,t-m]+F(t)-F(t-1))))
    w=max(w,abs(x['move']-x['window']).max()/(2*R))
check(f'exact identity, max error {e:.1e}; |movement-window|/2R max {w:.3f}',e<1e-10 and w<=1)
# 2 drift per cycle, repeating random data
e=0
for W,L in ((13,12),(13,5),(13,24),(25,12),(25,7),(3,4),(4,5),(5,7),(2,3),(6,8)):
    P=rnd(rng,L,3); r=drift(P,W); T=W+L*(2*W+40); x=splice(tile(P,T),W); K=20
    for n,k in (('move','move'),('window','move'),('half','half'),('mean','mean'),('meanpub','mean')):
        if n=='half' and W==2: continue
        e=max(e,abs((x[n][-1]-x[n][-1-K*L])/K-r[k]))
    for n,m in (('WISP',W-1),('HASP',(W-1)//2)):
        if m<1 or (n=='HASP' and W%2==0): continue
        g=(x[n][-m*L:].mean()-x[n][-2*m*L:-m*L].mean())/m if T>=2*m*L+W else None
        if g is not None: e=max(e,abs(g-r['mean']))
check(f'drift per cycle, all splices, max error {e:.1e}',e<1e-9)
# 3 theorem: all drifts positive for L>=max(3,2W-1); formula (6)
lo=9;e=0
for W in list(range(2,41)):
    for L in (max(3,2*W-1),2*W+3):
        P=tq(*pattern(L,.2,.1,.7)); s=[S(P,j) for j in range(W)]
        e=max(e,max(abs(s[j]-.2*.1*L/2*np.sin(.7)*np.sin(2*np.pi*j/L)) for j in range(W)))
        lo=min(lo,min(s[1:]))
check(f'pattern: all S_j>0 for W=2..40 (min {lo:.1e}), formula error {e:.1e}',lo>0 and e<1e-12)
# 4 zero cases, arbitrary data
z=0;leak=0
for W,Ls in ((13,(2,3,4,6,12)),(25,(2,3,4,6,8,12,24))):
    for L in Ls:
        P=rnd(rng,L,4); x=splice(tile(P,W+8*24),W)
        for n in ('mean','WISP','HASP','meanpub'):
            z=max(z,abs(x[n][-1]-x[n][-1-24*3])) if n!='meanpub' else z
        leak=max(leak,abs(x['move'][-1]-x['move'][-1-L]-S(P,1)/W),abs(x['window'][-1]-x['window'][-1-L]-S(P,1)/W))
check(f'cycle divides W-1: mean, published window/half return ({z:.1e}); movement, window keep S1/W ({leak:.1e})',z<1e-10 and leak<1e-10)
# 5 upper bound Delta/W per period, random search
q=0
for _ in range(3000):
    W=int(rng.integers(2,15)); L=int(rng.integers(3,15)); lp=rng.choice([0.,.4],(L,2)); sh=rng.choice([0.,1.],L)
    P=tq(lp,np.c_[sh,1-sh]); q=max(q,max(abs(v)/L for k,v in drift(P,W).items() if k!='chain')*W/.4)
check(f'bound: largest drift per period times W/Delta = {q:.3f} <= 1',q<=1+1e-9)
sys.exit(bad>0)
