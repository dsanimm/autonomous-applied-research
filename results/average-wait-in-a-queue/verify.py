"""Independent checks for claim.md / proof.md. Exits nonzero on failure. Python integers/Fractions, or int64 fixed point
rounded DOWN (no overflow: mass < 2^40, weights < 2^20). Does not import or reuse the LP search code."""
import sys, random, json
from fractions import Fraction as F
from math import isqrt, comb
import numpy as np
# rational enclosure of ln 2 from the series 2*sum (1/3)^(2k+1)/(2k+1), tail < 9/8 * next term
s=sum(F(2,(2*k+1)*3**(2*k+1)) for k in range(40)); L_LO=s; L_HI=s+F(9,8)*F(2,81*3**81)
def cut(x,up,d=10**24):  # round to denominator d
    n=x.numerator*d//x.denominator; return F(n+(1 if up else 0),d)
L_LO,L_HI=cut(L_LO,0),cut(L_HI,1); assert L_LO<L_HI and L_HI-L_LO<F(1,10**20)
def m(x,r,b):
    p=1/F(b); q=1-p; t=p; tot=F(0); j=0
    while x-j*r>0: tot+=t*(x-j*r)**2; t*=q; j+=1
    return tot
def theta(r,b,bits=80):
    """[lo,hi] enclosure of the unique root by exact bisection (m(b-r-T/2) - T^2/4 is decreasing in T)"""
    lo,hi=F(0),2*(b-r)
    for _ in range(bits):
        mid=(lo+hi)/2; mid=F(round(mid*2**(bits)),2**bits)
        if not lo<mid<hi: break
        if m(b-r-mid/2,r,b)>=mid*mid/4: lo=mid
        else: hi=mid
    return lo,hi
bad=[]
def need(c,msg):
    if not c: bad.append(msg); print('FAIL',msg)
rnd=random.Random(7)
# 1. key lemma, exact: families where Theta is rational: b=s^2, T=2(b-r)/(1+s), valid when b-r-T/2<=r
n=0
while n<2000:
    s_=1+F(rnd.randint(1,60),100); b=s_*s_; r=F(rnd.randint(2,99),100); T=2*(b-r)/(1+s_); x=b-r-T/2
    if not 0<x<=r: continue
    need(m(x,r,b)==T*T/4,'root'); a=b-T/2; f=lambda y:m(a-y,r,b)
    y=a*F(rnd.randint(0,999),1000); u=(y+b*F(rnd.randint(0,400),100)) if rnd.random()<.4 else y*F(rnd.randint(0,100),100)
    phi=lambda u:max(u-y,0)**2-T*max(u-y,0)+f(max(y-u,0)+r)
    p=1/b; d=a-y; D0=m(d-r,r,b); De=m(d,r,b)-D0; be=2*De-2*d; ga=p*(2*d-De)
    need(phi(u)>=D0+be*u+ga*u*u,'minorant'); need(D0+be+ga*b==f(y),'mean of minorant'); n+=1
print('1a exact minorant checks',n)
for _ in range(800):   # general parameters; Theta known to 2^-80, tolerance 1e-18
    b=1+F(rnd.randint(1,1200),100); r=F(rnd.randint(5,99),100); T=theta(r,b)[0]; a=b-T/2
    y=a*F(rnd.randint(0,999),1000); u=b*F(rnd.randint(0,300),100) if rnd.random()<.5 else y*F(rnd.randint(0,100),100)
    p=1/b; d=a-y; D0=m(d-r,r,b); De=m(d,r,b)-D0
    ph=max(u-y,0)**2-T*max(u-y,0)+m(a-max(y-u,0)-r,r,b)
    need(ph-(D0+(2*De-2*d)*u+p*(2*d-De)*u*u)>=-F(1,10**18),'minorant general')
print('1b general-parameter minorant checks 800')
# 2. closed form Theta >= (1-r)+2(1-ln2)c and Theta > (1-r)(1+c): exact, using ln2 lower bound (harder direction)
n=0
for c in [F(1,1000),F(1,50),F(1,5),F(1,2),1,F(3,2),2,F(21,10),3,5,7,8,9,20,60]:
    for ri in [1,3,10,20,30,38,39,45,60,80,90,97,99]:
        r=F(ri,100); b=1+F(c)
        for T,strict in ((1-r+2*(1-L_LO)*c,0),((1-r)*b,1)):
            v=m(b-r-T/2,r,b)-T*T/4; need(v>0 if strict else v>=0,('closed form',c,ri,strict)); n+=1
k_lo,k_hi=1-L_HI,1-L_LO; s3hi=F(isqrt(3*10**40)+1,10**20)
need(2*L_LO-k_hi*(3*s3hi-1)>0,'step b, c=2')
psi=lambda c:L_LO*(1+c)+3*(L_LO*c-1)-k_hi*(1+c)**2
need(psi(2)>0 and psi(5)>0,'step c1')
for c in (5,7): need(F(125,216)*(16*L_LO*c-34)>=k_hi*c*(1+c),'step c2')
need(2*F(1,2)*F(12,25)*L_LO**3/6*F(49,8)>=F(3,2)-2*L_LO,'step c3')
print('2 closed-form checks',n,'+ constants')
# 3. rigorous lower bounds on E W versus the claimed upper bounds
def lowerEW(U,V,steps,cap):   # dict value->integer weight, sums 1024 each
    z=np.zeros(cap,dtype=np.int64); z[0]=1<<40; best=0
    inc={}
    for u,a in U.items():
        for v,c in V.items(): inc[v-u]=inc.get(v-u,0)+a*c
    w=np.arange(cap)
    prev=-1
    for t in range(steps):
        nz=np.zeros(cap,dtype=np.int64)
        for d,q in inc.items():
            y=(z*q)>>20
            if d>=0: nz[d:]+=y[:cap-d]
            else: nz[:cap+d]+=y[-d:]; nz[0]+=int(y[:-d].sum())
        z=nz
        if t%50==49:
            e=int(z@w)  # < 2^40*900, no overflow
            if e<=prev*(1+1e-7): break
            prev=e; best=max(best,e)
    return F(best,1<<40)
def bounds(U,V):
    eu=F(sum(k*a for k,a in U.items()),1024); eu2=F(sum(k*k*a for k,a in U.items()),1024)
    ev=F(sum(k*a for k,a in V.items()),1024); ev2=F(sum(k*k*a for k,a in V.items()),1024)
    r=ev/eu; c=eu2/eu**2-1; vv=(ev2-ev**2)/eu**2; e=1-r
    T=theta(r,1+c,50)[0]-F(1,10**9)
    t1=(c+vv+e*e)/(2*e)-T/2; t2=((1-2*(1-L_HI)*e)*c+vv)/(2*e); da=((1-e*e)*c+vv)/(2*e)
    return [x*eu for x in (t1,t2,da)],r,c
def pmf(g,k,hi,zero):
    pts=g.sample(range(0,hi+1),k)
    if zero: pts[0]=0; pts=list(dict.fromkeys(pts))
    cuts=sorted(g.sample(range(1,1024),len(pts)-1)); ws=[b-a for a,b in zip([0]+cuts,cuts+[1024])]
    return dict(zip(pts,ws))
def heldout(seed=20261222,N=300):
    g=random.Random(seed); res=[]
    while len(res)<N:
        U=pmf(g,g.randint(2,4),g.choice([4,10,25,40]),g.random()<.5); V=pmf(g,g.randint(1,4),g.choice([4,10,25]),False)
        eu=sum(k*a for k,a in U.items()); ev=sum(k*a for k,a in V.items())
        if len(U)<2 or eu==0 or not .05<ev/eu<.97: continue
        (t1,t2,da),r,c=bounds(U,V); lo=lowerEW(U,V,1500,500); res.append((float(lo),float(t1),float(t2),float(da),float(r),float(c)))
        need(lo<=t1,('T1 violated',U,V)); need(lo<=t2,('T2 violated',U,V))
    return res
R=heldout(); q=[x[0]/x[1] for x in R]
print('3 held-out queues',len(R),'violations of T1',sum(x[0]>x[1] for x in R),'of T2',sum(x[0]>x[2] for x in R),'max E[W]/T1 %.4f'%max(q),
      '| T2 below Daley in',sum(x[2]<x[3] for x in R),'| T1 below Daley in',sum(x[1]<x[3] for x in R))
# 4. stress: near-extremal arrivals {0,b}, near-constant service (development instances, not held out)
w=0
for b,n in ((2,20),(4,16),(2,16)):
    for rq in (n//4,n//2,3*n//4,n-2):
        U={0:1024-1024//b,b*n:1024//b}
        for V in ({rq:1024},{rq-1:512,rq+1:512},{rq-1:1024-64,rq+15:64}):
            (t1,t2,da),r,c=bounds(U,V); lo=lowerEW(U,V,1500,900); need(lo<=t1 and lo<=t2,'stress'); w=max(w,float(lo/t1))
print('4 stress max E[W]/T1 %.4f'%w)
json.dump({'heldout':R},open('heldout.json','w'))
import subprocess,os
rc=subprocess.run([sys.executable,'-B',os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_region.py')]).returncode
need(rc==0,'region cover for formula (3.4)')
print('FAILED' if bad else 'ALL PASSED'); sys.exit(1 if bad else 0)
