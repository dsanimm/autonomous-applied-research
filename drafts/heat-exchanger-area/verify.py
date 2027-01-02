"""Re-checks the claim. Exit code 1 on failure. About 10 s, one thread."""
from hen import *
from fractions import Fraction as Q
from scipy.optimize import linear_sum_assignment as lsa
import sys
rng=np.random.default_rng(3);bad=[]
def ck(n,ok):
    print(("ok   " if ok else "FAIL ")+n,flush=True); ok or bad.append(n)
# 1 finite stream sets (isothermal unit duties, a generic adversarial sampler): Bath<=G*min, Bath<=S*min, formula bound<=min<=Bath
def both(T,t,a,b):
    C=T[:,None]-t[None];c=np.where(C>1e-12,(a[:,None]+b[None])/np.maximum(C,1e-12),1e9);i,j=lsa(c);return ((a+b)/(T-t)).sum(),c[i,j].sum()
w=[0,0,0,0];N=12000
for k in range(N):
    n=rng.integers(1,8);r=1+10**rng.uniform(-1,2);L=1+10**rng.uniform(-1.5,2)
    lev=np.r_[0,1,rng.random(2)];T=1+(L-1)*np.sort(rng.choice(lev,n)+1e-7*rng.random(n))[::-1];t=(L-1)*np.sort(rng.choice(lev,n)+1e-7*rng.random(n))[::-1];t=np.minimum(t,T-1)
    x=rng.random(2*n);x=np.where(rng.random(2*n)<.8,x>.5,x);a,b=1+(r-1)*x[:n],1+(r-1)*x[n:]
    B,m=both(T,t,a,b);D=(T-t).min();R=T[0]-t[-1];l=R/D;rr=max(a.max(),b.max())/min(a.min(),b.min())
    cert=(a.min()+b.min())*(1/(T-t)).sum()+((a-a.min())/(T-t[-1])).sum()+((b-b.min())/(T[0]-t)).sum()
    w[0]=max(w[0],B/m/G(rr,l));w[1]=max(w[1],B/m*(a.min()+b.min())/(a.max()+b.max()));w[2]=max(w[2],cert/m);w[3]=max(w[3],m/B)
ck(f"{N} random sets: max of ratio/G, ratio/S, formula/min, min/Bath = {[round(float(z),6) for z in w]}",max(w)<=1+1e-9)
# 2 the two families reach F3 and F4 (exact optimum by assignment, tiny ordering offsets)
e=1e-9;err=0
for r in(1.2,2,3,5,10,50):
    for L in(1.1,2,5,20,38,300):
        U=(L+1)/2;T=np.array([L,L-U+1+e,L-U+1-e]);t=np.array([L-U+e,L-U-e,0.]);B,m=both(T,t,np.array([1,r,1.]),np.array([1,r,1.]));err=max(err,1-B/m/F3(r,L))
        T=np.array([L+e,L-e,1]);t=np.array([L-1,e,-e]);B,m=both(T,t,np.array([r,1,1.]),np.array([1,1,r]));err=max(err,1-B/m/F4(r,L))
ck(f"families reach F3, F4; worst shortfall {err:.1e}",err<1e-6)
# 2b the same families with equal finite spans w=e^2, ratio exactly r and range exactly L times the smallest vertical difference
err=dl=0;e=1e-6;wd=e*e
for r in(1.2,2,3,5,10,50):
    for L in(1.1,2,5,20,38,300):
        U=(L*(1+2*e)+1-e-wd)/2;V=L*(1+e)-2*e-wd
        for T,t,a,b,F in((np.array([U-1,e,-e]),np.array([-1+e,-1-e,-e-U]),[1,r,1.],[1,r,1.],F3),(np.array([V+e,V-e,1]),np.array([V-1,e,-e]),[r,1,1.],[1,1,r],F4)):
            B,m=both(T,t,np.array(a,float),np.array(b,float));dl=max(dl,abs((T[0]-t[-1]+wd)/(T-t).min()/L-1));err=max(err,1-B/m/F(r,L))
ck(f"fixed-range families: range error {dl:.1e}, worst shortfall {err:.1e}",dl<1e-9 and err<1e-3)
# 3 exact rational checks of the algebra
ok=True
for i in range(1,60):
    for j in range(1,60):
        r=1+Q(i*i,40);L=1+Q(j*j,40);one=(r+1)*L/(2*L+r-1);two=r*(L+1)/(L+2*r-1);g=one if L<=r else two
        ok&=g==max(one,two) and g<r and F3(r,L)<=g and F4(r,L)<=g
        ok&=(g<=Q(105,100)*F4(r,L)) if L<=r else (g<=Q(115,100)*F3(r,L))
ck("G=max of its two branches, G<r, F3,F4<=G, gap <5% (lambda<=r) and <15% (lambda>=r)",ok)
ck("thresholds at lambda=30 and r=10",G(1.107,30)<1.1<F3(1.122,30) and G(10,1.125)<=1.1+1e-12 and F4(10,1.137)>1.1)
# 4 worked stream sets
A,lo,up,cert,r,L=show("three hot, three cold, h 1 and 0.1",*demo(),1);ck("demo ratio >= 5.7",A/up>5.7 and abs(A-1881)<1 and A/lo<=G(r,L)+1e-9)
A2=show("same with h 1 and 1/3",*demo(r=3.),1);A3=show("same with h 1 and 1/2",*demo(r=2.),1)
ck("r=3 ratio >= 2.25, r=2 ratio >= 1.59",A2[0]/A2[2]>=2.25 and A3[0]/A3[2]>=1.59)
h,c,Qh,Qc=with_utils(ahmad_hot,ahmad_cold,30,(300,299,.05),(20,60,.2));A,lo,up,cert,r,L=show("published five-stream set",h,c,3.)
ck("published Bath 3006.42 and utilities reproduced; ratio >= 1.30",abs(A-3006.42)<.1 and abs(Qh-1456.72)<.01 and A/up>1.3)
sys.exit(1 if bad else 0)
