"""Re-checks claim.md / proof.md. Exact rationals where stated. Exits nonzero on failure."""
import sys, time, itertools
from fractions import Fraction as Fr
from math import sqrt
import numpy as np
t0=time.time(); bad=[]
def ok(name,c):
    print(('ok   ' if c else 'FAIL ')+name, f'[{time.time()-t0:.1f}s]', flush=True)
    if not c: bad.append(name)

# ---------- formulas under test ----------
def e1(r): return r**3/(5+6*r) if r<=1.5 else r**3/(2+4*r+2*sqrt(6*r))
def e4(r): return r**3/(6+8*r+12*sqrt(r))
def e5(r): return r**3/(10.25+12*r) if r<=1.05 else r**3/(5+7*r+sqrt(105*r))
R0=((1.4*sqrt(10)+sqrt(147.6))/8)**2
def e2(r):
    assert r<=R0; return r**3/(80+84*r) if r<=10/9 else r**3/(40+48*r+24*sqrt(10*r))

# ---------- three-moment solver, exact or float; returns signed hogging moment per loaded span ----------
def hog(L,s,zero=Fr(0)):
    n=len(L); m=n-1
    d=[2*(L[i]+L[i+1]) for i in range(m)]; o=[L[i+1] for i in range(m-1)]
    b=[zero]*m; b[s-1]=zero+1
    for i in range(1,m):
        f=o[i-1]/d[i-1]; d[i]-=f*o[i-1]; b[i]-=f*b[i-1]
    x=[zero]*m
    for i in range(m-1,-1,-1): x[i]=(b[i]-(o[i]*x[i+1] if i<m-1 else 0))/d[i]
    x=[zero]+x+[zero]
    return [L[j]**3*(x[j]+x[j+1])/4 for j in range(n)]
def ratio(q,s,k):
    t=sum(v for v in q if v>0)
    c=sum(q[j] for i in range(k) for j in (s-1-2*i,s+2*i) if 0<=j<len(q))
    return t/c

# ---------- 1. stated extremal beams, exact ----------
def ex(L,s,k,val): return ratio(hog([Fr(x) for x in L],s),s,k)==1+val
H=Fr(1,2)
c=all(ex([r,1,1,1,1,r],3,1,r**3/(5+6*r)) for r in (Fr(1),Fr(6,5),Fr(3,2)))
c&=ex([6,2,1,1,2,6],3,1,Fr(216,2+24+12))                    # a2=sqrt(2r/3)=2 at r=6
c&=ex([1,1,1,1],1,1,Fr(1,26)) and ex([1,1,2,4],1,1,Fr(64,6+32+24))
c&=ex([1]*5,2,1,Fr(4,89)) and ex([1,1,1,2,Fr(21,5)],2,1,Fr(21,5)**3/(5+Fr(147,5)+21))
c&=ex([1]*10,5,2,Fr(1,164))
r=Fr(5,2); c&=ex([r,Fr(5,3),1,1,1,1,1,1,Fr(5,3),r],5,2,r**3/(40+120+120))   # sqrt(10r)=5
ok('extremal beams attain the formulas exactly (k=1: n=4,5,6; k=2: n=10)',c)

# ---------- 2. exact enumeration: no beam exceeds the bound (1/F compared in floats after exact solve) ----------
c=True; cnt=0
for r in (Fr(6,5),Fr(3,2),Fr(2),Fr(3)):
    vals=(Fr(1),(1+r)/2,r); f=float(r)
    for n in (3,4,5,6,7):
        lim={3:0,4:e4(f),5:e5(f)}.get(n,e1(f))
        for L in itertools.product(vals if n<7 else (Fr(1),r),repeat=n):
            for s in range(1,n//2+1):
                cnt+=1; c&= float(ratio(hog(L,s),s,1)-1)<=lim+1e-12
ok(f'exact enumeration, n=3..7, {cnt} support cases under bound',c)

# ---------- 3. independent beam-element solver (stiffness method), elastic/fixed/pinned outer ends ----------
rng=np.random.default_rng(1)
def fe_hog(L,s,kl,kr):
    """slope-deflection: unknown rotations at every support, EI=1, end rotational springs; no three-moment equation."""
    n=len(L); K=np.zeros((n+1,n+1)); F=np.zeros((n+1,n))
    for j,l in enumerate(L):
        K[j:j+2,j:j+2]+=np.array([[4,2],[2,4]])/l; F[j,j]+=l*l/12; F[j+1,j]-=l*l/12   # clockwise-positive end loads
    K[0,0]+=kl; K[n,n]+=kr
    th=np.linalg.solve(K,F); l=L[s-1]
    M=(2*th[s-1]+4*th[s])/l; M[s-1]+=l*l/12      # end moment on the left element at support s
    return M
L=[1.,1.7,1.2,2.,1.4,1.1]
ok('two solvers agree',all(np.allclose(fe_hog(L,s,0,0),[float(v) for v in hog(L,s,0.)]) for s in range(1,6)))
c=True; worst={}
for it in range(60000):
    r=float(rng.choice([1.05,1.2,1.5,2,3,4.2])); n=int(rng.integers(3,13)); s=int(rng.integers(1,n))
    u=rng.random(n); u=np.round(u) if it%3==0 else (np.where(rng.random(n)<.4,np.round(u),u) if it%3==1 else u)
    L=1+(r-1)*u; kl,kr=rng.choice([0,0,1e9,rng.exponential(3)],2)
    q=fe_hog(L,s,kl,kr); a,b=ratio(q,s,1)-1,ratio(q,s,2)-1
    c&= a<=e1(r)+1e-9 and b<=e2(r)+1e-9
    if kl==kr==0 and n<=5: c&= a<=(0 if n==3 else e4(r) if n==4 else e5(r))+1e-9
    w=worst.setdefault(r,[0,0]); w[0]=max(w[0],a/e1(r)); w[1]=max(w[1],b/e2(r))
ok('60000 random beams, n=3..12, mixed end fixity, k=1 and k=2 under bound',c)
print('     largest random value / bound:',{k:[round(float(x),3) for x in v] for k,v in worst.items()})
# extremes should be reached by local search from a random start
from scipy.optimize import minimize
c=True
for r in (1.2,2.,3.):
    for n,s,k,tgt in ((6,3,1,e1(r)),(8,4,1,None),(10,5,2,e2(r))):
        f=lambda y:-(ratio(fe_hog(1+(r-1)*np.clip(y,0,1),s,0,0),s,k)-1)
        v=max(-minimize(f,rng.random(n),method='L-BFGS-B',bounds=[(0,1)]*n,options=dict(ftol=1e-15,gtol=1e-11)).fun for _ in range(4))
        c&= v<=(e1(r) if k==1 else e2(r))+1e-9 and (tgt is None or v>tgt*(1-1e-4))
ok('local search reaches the bound at n=6 (k=1), n=10 (k=2) and never passes it',c)

# ---------- 4. steps of the proof ----------
c=True
for _ in range(3000):                       # Lemma 1: T_j <= r^2 u_j/2, exact
    r=Fr(int(rng.integers(10,80)),10); m=int(rng.integers(1,8))
    a=[1+(r-1)*Fr(int(rng.choice([0,0,1,2,5,9,10,10])),10) for _ in range(m)]
    g=Fr(int(rng.integers(0,6)),10); cc=[0]*m; u=[0]*(m+2); T=[0]*(m+2)
    for j in range(m-1,-1,-1):
        cc[j]=g if j==m-1 else a[j]/(2*a[j]+u[j+1]); u[j]=a[j]*(2-cc[j])
        T[j]=(1-cc[j])*a[j]**3+(cc[j]*cc[j+1]*T[j+2] if j<m-1 else 0); c&= T[j]<=r*r*u[j]/2
ok('Lemma 1, exact, 3000 random sides',c)
def P(a):
    n=len(a); a=[0]+list(a); V=[0]*(n+2); V[n]=1
    for j in range(n-1,0,-1): x=a[j+1]/a[j]; V[j]=(2+2*x)*V[j+1]-x*V[j+2]
    return sum(a[j]**3*(V[j]-V[j+1]) for j in range(1,n-1,2))
c=True
for _ in range(300):
    b2,b3,b4,r=[Fr(int(v),7) for v in rng.integers(7,40,4)]
    B=3*b2/b3+2/b3+4+2/b2+b3**2; D=12*b2+8+12*b3+6*b3/b2+2*b3**3
    c&= P([Fr(1),b2,b3,b4,r])==(3*b4+4*r)*B+(1+r/b4)*D and P([Fr(1),b2,r])==3*b2+2+4*r+2*r/b2
ok('expanded P_1 and P_2 equal the recursion (exact, 300 points)',c)

# ---------- 5. table; for every k a tangent-plane certificate of the convex problem ----------
def table(k,r):
    m=2*k-1; Lr=np.log(r); g=lambda y: P([1.]+list(np.exp(y))+[r])
    if r==1: return 1/g(np.zeros(m)),1/g(np.zeros(m))
    gr=lambda y: np.array([g(y+1e-30j*np.eye(m)[i]).imag/1e-30 for i in range(m)])/g(y)
    o=minimize(lambda y:np.log(g(y)),np.full(m,Lr/2),jac=gr,method='L-BFGS-B',bounds=[(0,Lr)]*m,options=dict(ftol=1e-16,gtol=1e-12,maxiter=2000))
    y=o.x; d=gr(y); low=np.log(g(y))+np.minimum(d*(0-y),d*(Lr-y)).sum()
    return r**3/g(y), r**3/np.exp(low)          # attained value, certified upper bound
claimed={1:(9.09,.610,.0436),1.2:(14.16,.956,.0685),1.5:(24.11,1.647,.1185),2:(47.26,3.288,.2390),3:(120.08,8.559,.6351)}
c=True
for r,row in claimed.items():
    v=[table(k,r) for k in (1,2,3)]
    print('     r',r,'worst error % for 1,2,3 loaded spans per side:',[f'{100*x[0]:.4f}..{100*x[1]:.4f}' for x in v])
    c&= all(abs(100*x[0]/w-1)<2e-3 and x[1]/x[0]-1<1e-4 for x,w in zip(v,row))
    c&= abs(v[0][0]-e1(r))<1e-9 and abs(v[1][0]-e2(r))<1e-7
ok('table values and certificates',c)
print('FAILED: '+', '.join(bad) if bad else 'ALL PASSED'); sys.exit(bool(bad))
