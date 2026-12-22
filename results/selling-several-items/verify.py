"""Re-checks claim.md / proof.md. Exits nonzero on failure. Run: python -B verify.py  (two single-thread processes)"""
import os; os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']='1'
import sys, subprocess
if len(sys.argv)==1:
    ps=[subprocess.Popen([sys.executable,'-B',__file__,k]) for k in 'ab']
    sys.exit(0 if all([p.wait()==0 for p in ps]) else 1)
part=sys.argv[1]
import numpy as np
from fractions import Fraction as Fr
from lp_check import solve, grid, U, L, S
ok=True
def check(name,cond,info=''):
    global ok; ok&=bool(cond); print('PASS' if cond else 'FAIL',name,info,flush=True)
rng=np.random.default_rng(7)

# 1. Key inequality of Theorem 2: T(min(w,tau)) <= Lambda * E[w^-], random convex w, random nondecreasing densities.
def dens():
    k=rng.integers(3)
    if k==0: return (lambda t:1+0*t),(lambda t:0*t)
    s=rng.uniform(.1,.95)
    if k==1: return (lambda t:1-s+2*s*t),(lambda t:2*s+0*t)
    return (lambda t:1-s+3*s*t*t),(lambda t:6*s*t)
def trial(m,n):
    t=(np.arange(n)+.5)/n; X=np.stack(np.meshgrid(*[t]*m,indexing='ij'),-1).reshape(-1,m)
    ds=[dens() for _ in range(m)]
    F=lambda Z:np.prod([ds[i][0](Z[:,i]) for i in range(m)],0)
    gam=rng.uniform(.02,.95,m)*rng.choice([1,1,.1],m); C=gam.max(); c=np.array([gam[i]/ds[i][0](0.) for i in range(m)])
    r=[ds[i][0](0.)/ds[i][0](1.) for i in range(m)]; K=sum(2*min(gam[i],gam[l])/(r[i]*r[l]) for i in range(m) for l in range(i))
    th=1-C; Z=X+c; f=F(X)
    log=sum(Z[:,i]*ds[i][1](X[:,i])/ds[i][0](X[:,i]) for i in range(m))
    M=np.max((m+1+K+log)*f/F(th*X)); Lam=M/th**(m+1)
    J=rng.integers(1,5); Q=rng.uniform(0,1,(J,m))**rng.choice([.3,1,3]); k=10**rng.uniform(-1.3,.2)
    off=-k-rng.uniform(0,1,J)*rng.choice([0,.3,1]); off[0]=-k
    V=X@Q.T+off; j=V.argmax(1); w=V[np.arange(len(X)),j]; g=Q[j]
    tau=C*k/th; lo=w<tau
    T=np.mean(f*np.where(lo,(Z*g).sum(1)-w,-tau)); E=np.mean(f*np.maximum(-w,0))
    return T,Lam*E
worst={}
for m,n,N in (((2,300,1200),) if part=='a' else ((1,20000,1000),(3,48,250))):
    r=[]
    for _ in range(N):
        T,B=trial(m,n); r.append((T-B, T/B if B>0 else 0))
    r=np.array(r); worst[m]=r[:,1].max()
    check(f'key inequality m={m}, {N} random cases',np.all(r[:,0]<=2.0/n),'max(T-bound)=%.2e, max ratio=%.3f'%(r[:,0].max(),worst[m]))

if part=='b':
    # 2. One remaining uniform item: bound equals the known exact threshold 2/(1-c)^2. Test w at lambda slightly below: gain > 0.
    for c in (0.,.3,.6):
        Mx=(1-c)/2; lam=2/(1-c)**2; R=(1+c)**2/4; best=-1
        for s in np.linspace(.01,1,100):
            for k in np.linspace(.002,.3,150):          # w = s*(x-c) - k, plus slope (1-s) above the monopoly price
                z=min(k/s,1.); T=s*0+k+(1-s)*(c+Mx)*(1-Mx)   # T(x-c)=c ->
                T=s*c+k+(1-s)*(c+Mx)*(1-Mx)
                zE=k*z-s*z*z/2 if k<=s*Mx else 1e9
                best=max(best,T-R-.97*lam*zE)
        check(f'm=1 uniform c={c}: threshold cannot be lowered 3%',best>1e-7,'gain %.2e'%best)

    # 3. Uniform [0,1]^2 rest: optimal two-item utility v, zero set 1/3 => threshold 3 exact.
    n=3000;t=(np.arange(n)+.5)/n;X,Y=np.meshgrid(t,t,indexing='ij');B=(4-2**.5)/3
    A=np.stack([0*X,X-2/3,Y-2/3,X+Y-B]);pay=np.array([0,2/3,2/3,B]);j=A.argmax(0);v=A.max(0);p=pay[j]
    R2=(12+2*2**.5)/27
    check('two-item optimum value',abs(p.mean()-R2)<1e-3,'%.5f vs %.5f'%(p.mean(),R2))
    check('zero-utility probability 1/3',abs((j==0).mean()-1/3)<1e-3,'%.5f'%(j==0).mean())
    for a,eps in ((2.,.1),(2.5,.05),(2.9,.01)):
        gain=eps-np.mean((p+a+eps)*np.minimum(1,np.maximum(eps-v,0)))
        check(f'c=(0,0), c3={a}: raising all prices by {eps} beats the reduction',gain>0,'gain %.5f'%gain)

    # 4. c=(5/2,0): the reduction is beaten for every c3 (exact rational arithmetic).
    for a in (1,10,1000,10**6):
        e=Fr(1)/(a+3); g=e-(Fr(5,2)+a+e)*e*e/4-(3+a+e)*e**3/6
        check(f'c=(2.5,0), c3={a}: reduction beaten',g>0 and e<=Fr(1,2),'gain %.3e'%float(g))

# 5. Independent discretised linear programs (last item is the one sold at its lowest value; sizes n^items).
def bnd(c): m=len(c);return (m+1+2*sum(min(c[i],c[j]) for i in range(m) for j in range(i)))/(1-max(c))**(m+1)
runs=[('uniform',(0,0),(U,U,U),3,True,5),('uniform',(.2,.1),(U,U,U),bnd((.2,.1)),True,5),('uniform',(.6,.5),(U,U,U),bnd((.6,.5)),True,5),
      ('uniform',(0,0),(U,U,U),1,False,5),('nonuniform',(0,0),(L,S,L),40,True,5),('nonuniform',(.3,.2),(L,S,S),2,False,5),
      ('uniform, 4 items',(.2,.2,.1),(U,)*4,bnd((.2,.2,.1)),True,3),('uniform, 4 items',(.2,.2,.1),(U,)*4,1,False,3)]
if part=='a':
  for name,cs,d,c3,red,n in runs:
    P2,w2=grid(cs,d[:-1],n);R,_=solve(P2,w2);P,w=grid(cs+(c3,),d,n);R3,q=solve(P,w);gap=R3-R-c3-.5/n
    check(f'LP {name} c={cs} last={c3:.2f} reduction optimal={red}',(abs(gap)<1e-7*max(1,c3))==red,'gap %.2e'%gap)
sys.exit(0 if ok else 1)
