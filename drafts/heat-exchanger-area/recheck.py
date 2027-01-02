"""Independent check of what README.md adds: Colberg (1989) Example 2.1, and the quoted thresholds and worked sets.
Own composite curves and transport program; nothing imported from verify.py."""
import os,sys
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
bad=0
def chk(n,ok,i=""):
    global bad; bad+=not ok; print("PASS" if ok else "FAIL",n,i,flush=True)
# stream: (hot end, cold end, duty, film coefficient), constant heat capacity
def dens(S,m=40000):
    """temperature and mean resistance as functions of cumulative duty from the hot end, by sorting thin slices"""
    T=np.concatenate([np.linspace(a,b,m,endpoint=False)+(b-a)/(2*m) for a,b,Q,h in S]);q=np.concatenate([np.full(m,Q/m) for a,b,Q,h in S])
    R=np.concatenate([np.full(m,1/h) for a,b,Q,h in S]);o=np.argsort(-T,kind="stable");return T[o],q[o],R[o]
def bath(hot,cold):
    """integral of (hot resistance + cold resistance)/vertical difference over duty"""
    a,b=dens(hot),dens(cold);Ha=np.cumsum(a[1]);Hb=np.cumsum(b[1]);Hb*=Ha[-1]/Hb[-1];E=np.union1d(Ha,Hb);E=E[np.r_[True,np.diff(E)>1e-12]]
    w=np.diff(np.r_[0,E]);mid=E-w/2;i=np.minimum(np.searchsorted(Ha,mid),len(Ha)-1);j=np.minimum(np.searchsorted(Hb,mid),len(Hb)-1)
    d=a[0][i]-b[0][j];return (w*(a[2][i]+b[2][j])/d).sum(),d.min()
def minarea(hot,cold,w):
    """[dual-feasible lower bound, area of a feasible set of counter-current matches]"""
    def cut(S):
        o=[]
        for a,b,Q,h in S:
            n=max(1,int(np.ceil((a-b)/w)));g=np.linspace(a,b,n+1);o+=[(g[k],g[k+1],Q/n,1/h) for k in range(n)]
        return np.array(o)
    H,C=cut(hot),cut(cold);R=H[:,3:4]+C[:,3];far=H[:,:1]-C[:,1];d1=H[:,:1]-C[:,0];d2=H[:,1:2]-C[:,1]
    def solve(c):
        i,j=np.nonzero(np.isfinite(c));k=np.arange(len(i));m,n=c.shape
        A=coo_matrix((np.ones(2*len(i)),(np.r_[i,m+j],np.r_[k,k])),shape=(m+n,len(i))).tocsr()
        r=linprog(c[i,j],A_eq=A,b_eq=np.r_[H[:,2],C[:,2]],method="highs");u=r.eqlin.marginals[:m];v=(c-u[:,None]).min(0)
        return r.fun,u@H[:,2]+v@C[:,2]
    with np.errstate(all="ignore"):
        lm=np.where(abs(d1-d2)<1e-7,(d1+d2)/2,(d1-d2)/np.log(d1/d2));lo=np.where(far>1e-9,R/far,np.inf);up=np.where((d1>1e-2)&(d2>1e-2),R/lm,np.inf)
    return solve(lo)[1],solve(up)[0]
def G(r,L): return (r+1)*L/(2*L+r-1) if L<=r else r*(L+1)/(L+2*r-1)
F3=lambda r,L:(r*(L+1)+4)/(L+2*r+3)
# Colberg Table 2.1. The scan is poor: 395, 353, 520 K and capacities 4, 6, 5, 10 kW/K are the readings that satisfy the stated
# utility duties (620 and 230 kW) and reproduce the printed composite-curve area.
def colberg(l=.2): return [(395,343,208,2.),(405,288,702,l),(520,520,620,2.)],[(493,293,1000,2.),(383,353,300,l),(288,278,230,2.)]
h,c=colberg();chk("Colberg duties balance",sum(s[2] for s in h)==sum(s[2] for s in c))
B,D=bath(h,c);lo,up=minarea(h,c,1.5);chk("Colberg 2.1: composite-curve area 295.6 reproduced, printed minimum 258.8 inside the computed bracket",abs(B-295.6)<.3 and lo<=258.8<=up+.05,f"Bath {B:.2f}, minimum in [{lo:.1f}, {up:.1f}], excess at least {100*(B/up-1):.1f}%, printed 14.2%; min difference {D:.2f} K")
L=(520-278)/D;chk("  below the proved limit",B/lo<G(10,L),f"range/min difference {L:.1f}, limit {G(10,L):.2f}")
h,c=colberg(.21);B,D=bath(h,c);lo,up=minarea(h,c,1.5);chk("same set with 0.21 for 0.2 (spread 9.52, strictly under ten)",B/up>1.1,f"Bath {B:.1f}, minimum at most {up:.1f}, excess at least {100*(B/up-1):.1f}%")
# worked sets quoted in the claim
for r,want in((10.,5.7),(3.,2.25),(2.,1.59)):
    l=1/r;h=[(400,399.75,1000,1.),(215.5,215.25,1000,l),(214.75,214.5,1000,1.)];c=[(205.5,205.25,1000,1.),(204.75,204.5,1000,l),(20.25,20,1000,1.)]
    B,D=bath(h,c);lo,up=minarea(h,c,.05);chk(f"worked set r={r:g}",B/up>=want and B/lo<=G(r,(400-20)/D),f"Bath {B:.1f}, minimum in [{lo:.1f}, {up:.1f}], ratio at least {B/up:.3f}")
chk("thresholds at range ratio 30",G(1.107,30)<1.1 and F3(1.122,30)>1.1,f"{G(1.107,30):.5f} {F3(1.122,30):.5f}")
sys.exit(bad>0)
