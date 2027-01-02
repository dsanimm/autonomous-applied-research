"""Re-checks the core of README.md and proof.md (about a minute, standard library + NumPy). Exits nonzero on failure."""
import os
for v in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import math, random, numpy as np
from fractions import Fraction as F
from families import solve,gated,nested,parse,root
import circ_enum as ce
H=F(1,2)
def ok(c,msg):
    print(("ok   " if c else "FAIL ")+msg)
    if not c: raise SystemExit(1)
# --- no recycle (proof.md, section 1): bound g(p)=max over all rules f with E f=1/2 of E[f(K-Np)]/(pq) (exact Neyman-Pearson optimum) never exceeds N 2^(1/N)/2
worst=0
for N in range(1,61):
    top=N*2**(1/N)/2
    for p in np.r_[np.linspace(.5,.9999,1500),2**(-1/N)]:
        q=1-p; left=.5; s=0
        for k in range(N,-1,-1):
            w=min(left,math.comb(N,k)*p**k*q**(N-k)); s+=w*(k-N*p); left-=w
            if left<=0: break
        worst=max(worst,s/(p*q)/top)
ok(worst<1+1e-9,"no-recycle bound on a P grid, N=1..60; worst ratio %.12f"%worst)
for N in range(2,9):
    rt=[(i+1 if i<N-1 else 'C','T') for i in range(N)]; lo,hi=root(rt,0,H,F(1)); S=float(solve(rt,lo)[1])
    ok(abs(S-N*2**(1/N)/2)<1e-8,"cleaner line N=%d: S=%.6f at P=%.5f"%(N,S,lo))
# --- exhaustive N<=4 with floating-point roots, both measures, and the P=1/2 reading (exact version: certify.py)
for N,rr,rn in((1,1,1),(2,1.463525492,2**.5),(3,2,1.5*2**(1/3)),(4,2.478517228,2*2**.25)):
    b=[-9,-9]; half=-9
    for key,(d,c) in ce.run(N).items():
        a,t,cy=ce.dec(key,N)
        if sum(a)+sum(t)==0: continue
        A,B=sum(a),sum(t); dA=sum(a[k]*(4*k-2*N) for k in range(N+1)); dB=sum(t[k]*(4*k-2*N) for k in range(N+1))
        if not cy: half=max(half,(dA*B-A*dB)/(A+B)**2)
        D=[x-y for x,y in zip(a,t)]
        while D and D[-1]==0: D.pop()
        while D and D[0]==0: D.pop(0)
        if len(D)<2: continue
        for z in np.roots(D[::-1]):
            if z.real>0 and abs(z.imag)<1e-5*abs(z):
                x=z.real; w=x**np.arange(N+1); k=np.arange(N+1); p=x/(1+x)
                s=((k*a*w).sum()/(a*w).sum()-(k*t*w).sum()/(t*w).sum())/(4*p*(1-p)); b[cy]=max(b[cy],s)
    ok(abs(b[0]-rn)<1e-6 and abs(max(b)-rr)<1e-6 and max(b)<=(N+1)/2+1e-6,"N=%d exhaustive: best %.6f, without recycle %.6f; without recycle read at P=1/2: %.4f"%(N,max(b),b[0],half))
    ok(abs(half-{1:1,2:1,3:1.25,4:1.5}[N])<1e-12,"   P=1/2 reading")
# --- circuits above (N+1)/2: S evaluated exactly at one end of a narrow bracket of the root (bounds at the root itself: certify.py)
ex={5:("1,2 3,0 0,4 C,0 2,T",0,.5,.56),6:("1,T 2,T 3,T 4,0 5,0 3,C",0,.90,.93),8:("2,4 4,3 6,0 4,T 0,1 C,6 7,2 5,2",0,.50,.55)}
for N,(s,f,lo,hi) in ex.items():
    rt=parse(s); lo,hi=root(rt,f,F(lo).limit_denominator(1000),F(hi).limit_denominator(1000)); R,S,T=solve(rt,lo,f)
    ok(len(rt)==N and S>F(N+1,2) and (N==6 or 4*lo*(1-lo)*S>F(N+1,2)),"N=%d: S=%.6f > %.1f at P=%.6f, log-odds slope %.6f, load %.2f"%(N,S,(N+1)/2,lo,4*lo*(1-lo)*S,T))
rt=parse("1,2 3,0 0,4 5,1 0,T C,1"); lo,hi=root(rt,0,F(1,2),F(11,20)); S=solve(rt,lo)[1]
ok(4*lo*(1-lo)*S>F(7,2),"N=6: log-odds slope %.6f > 3.5 at P=%.6f"%(4*lo*(1-lo)*S,lo))
# N=10: four levels, three gates at each end, feed at second level from the bottom
rt,_=gated(4,3); lo,hi=root(rt,1,H,F(3,4)); R,S,T=solve(rt,lo,1)
ok(len(rt)==10 and 4*lo*(1-lo)*S>F(11,2),"N=10: S=%.6f at P=%.5f, log-odds slope %.5f, load %.2f"%(S,lo,4*lo*(1-lo)*S,T))
for g in range(0,6):
    for n in range(0,5):
        rt,f=gated(2*n+1,g); R,S,T=solve(rt,H,f); e=F(1,2**g); N=len(rt)
        assert R==H and S==(2*n+1+g+e*n*n)/(1+e*n) and S*S<=T and S<=N
        assert (S>F(N+1,2))==(g>=2 and n>=1)
        assert g or T==S*S==F(N+1,2)**2
ok(True,"gated family formula, exact rationals, 30 cases")
for g in(2,3):
    for n in range(1,3000):
        S=(2*n+1+g+F(n*n,2**g))/(1+F(n,2**g)); N=2*n+1+2*g
        assert S>F(N+1,2) and (g==2 or n<2 or S>F(N+2,2))
ok(True,"gated family beats (N+1)/2 for odd N>=7, and even N>=12 with one pass-through unit")
for r in(2,3):
    rt,f=nested(r,4); N=len(rt); hi=F(2,4**(r+1)); g=lambda q:solve(rt,1-q,f)[0]
    st=hi/16; x=st
    while g(x)>H: x+=st
    a,b=root(rt,f,1-x,1-x+st,25); R,S,T=solve(rt,a,f)
    ok(S>4**r/2-(2*r+3)/4 and S>F(N+1,2),"nested r=%d N=%d: S=%.3f at 1-P=%.6f, log-odds slope %.3f, load %.3g"%(r,N,S,1-a,4*a*(1-a)*S,T))
# load bound on random circuits
rng=random.Random(1); n_=0
while n_<300:
    N=rng.randint(1,7); ds=list(range(N))+['C','T']; rt=[(rng.choice(ds),rng.choice(ds)) for _ in range(N)]; p=F(rng.randint(1,19),20)
    try: R,S,T=solve(rt,p)
    except StopIteration: continue
    assert S*S<=T*R*(1-R)/(p*(1-p)); n_+=1
ok(True,"load bound S^2 <= T R(1-R)/(P(1-P)) on 300 random circuits, exact")
print("ALL PASSED")
