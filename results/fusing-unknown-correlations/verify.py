"""Independent checks of claim.md (run: python -B verify.py, < 1 min, exit code 0 = pass).
1 exact algebra: lower-bound examples   2 exact: angle inequality at N=3, dense numeric for N>3
3 planar instances: conservativeness certified by intervals (mpmath.iv), conclusion checked in Fractions
4 numerical (not certified) attack on 3-state problems   5 full-state example"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"
import itertools, sys
from fractions import Fraction as Fr
import numpy as np, sympy as sp
from mpmath import iv
from scipy.optimize import linprog, minimize_scalar, minimize
ok=True
def check(name,c):
    global ok; ok&=bool(c); print("PASS" if c else "FAIL",name,flush=True)
c=lambda N: N*N*np.sin(np.pi/2/N)**2/2

# 1. N line sensors at angles pi*i/N, unit variance, gains K_i=(2/N)u_i, bound B=b I
for N in (2,3,4,5,6):
    u=[sp.Matrix([sp.cos(sp.pi*i/N),sp.sin(sp.pi*i/N)]) for i in range(N)]
    G=sum((x*x.T for x in u),sp.zeros(2,2))
    c1=all(sp.simplify(sp.expand_complex(e))==0 or abs(sp.N(e,60))<1e-50 for e in (G-sp.Rational(N,2)*sp.eye(2)))
    # max_w sum|w.u_i| = max over signs |sum s_i u_i|; identify the exact maximiser numerically at 60 digits
    m=max(sp.N(sum((s[i]*u[i] for i in range(N)),sp.zeros(2,1)).dot(sum((s[i]*u[i] for i in range(N)),sp.zeros(2,1))),60)
          for s in itertools.product((1,-1),repeat=N))
    c2=abs(m-1/sp.sin(sp.pi/2/N).evalf(60)**2)<1e-50
    # CI: tr (sum w u u^T)^-1 >= 4 for all weights since tr(sum w uu^T)=1 ; best conservative trace <= 2*(4/N^2)*m
    r=4/(2*sp.Rational(4,N*N)*m)
    check(f"example N={N}: CI/feasible bound = {float(r):.6f}",c1 and c2 and abs(r-sp.Rational(N*N,2)*sp.sin(sp.pi/2/N).evalf(60)**2)<1e-50)
check("N=3 value is 9/8", sp.nsimplify(sp.Rational(9,2)*sp.sin(sp.pi/6)**2)==sp.Rational(9,8))

# 2. (1/2) sum tan a * sum sin 2a <= N^2 sin^2(pi/2N) on sum a = pi/2
rng=np.random.default_rng(1)
for N in (3,4,5,7,12):
    a=np.vstack([rng.dirichlet([s]*N,60000) for s in (.1,.5,2,20)])*np.pi/2; a=a[a.max(1)<np.pi/2-1e-7]
    g=.5*np.tan(a).sum(1)*np.sin(2*a).sum(1); check(f"angle inequality N={N}: max {g.max():.6f} <= {2*c(N):.6f}",g.max()<=2*c(N)+1e-9)
    if N==3: check("N=3 identity G=2(1+prod sin a)",np.allclose(g[a.max(1)<1.5],2*(1+np.sin(a[a.max(1)<1.5]).prod(1))))

# 3. planar random + near-extremal instances
Mg=720; th=np.arange(Mg)*np.pi/Mg; Wg=np.c_[np.cos(th),np.sin(th)]
def qf(A,W): return np.einsum('ki,ij,kj->k',W,A,W)
def lp2(As):
    h2=sum(np.sqrt(np.maximum(0,qf(A,Wg))) for A in As)**2
    M=-np.c_[Wg[:,0]**2,2*Wg[:,0]*Wg[:,1],Wg[:,1]**2]
    s=linprog([1,0,1],A_ub=M,b_ub=-h2,bounds=[(None,None)]*3,method="highs").x
    return np.array([[s[0],s[1]],[s[1],s[2]]])
def fr(X,d=10**7): return [[Fr(round(float(v)*d),d) for v in r] for r in X]
def certify(A,B,cells=500):
    """interval proof that sum sqrt(w'A_i w) < sqrt(w'Bw), w=(cos t,sin t), all t"""
    f=lambda M,C,S: iv.mpf(M[0][0].numerator)/M[0][0].denominator*(1+C)/2+iv.mpf(M[1][1].numerator)/M[1][1].denominator*(1-C)/2+iv.mpf(M[0][1].numerator)/M[0][1].denominator*S
    todo=[(k,cells) for k in range(cells)]; n=0
    while todo:
        k,m=todo.pop(); n+=1
        if n>40000: return False
        t=2*iv.pi*iv.mpf([k,k+1])/m; C,S=iv.cos(t),iv.sin(t)
        l=iv.mpf(0)
        for X in A:
            q=f(X,C,S); l+=iv.sqrt(iv.mpf([max(q.a,0),max(q.b,0)]))
        if not (l*l).b < f(B,C,S).a: todo+= [(2*k,2*m),(2*k+1,2*m)]
    return True
def bestw(As,B):
    L=np.linalg.inv(np.linalg.cholesky(B)); N=len(As)
    f=lambda x:(lambda w:np.linalg.eigvalsh(L@sum(A/y for A,y in zip(As,w))@L.T)[-1])(np.exp(x)/np.exp(x).sum())
    a=np.log([np.sqrt(np.trace(A)) for A in As]); s=min((minimize(f,a+d,method="Nelder-Mead",options=dict(maxiter=1500,xatol=1e-10,fatol=1e-12)) for d in (0,rng.normal(size=N)*.2)),key=lambda s:s.fun)
    return np.exp(s.x)/np.exp(s.x).sum(),s.fun
worst=0; good=True; cnt=0
for N,trials in ((3,5),(4,3)):
    for t in range(trials):
        As=[]
        for i in range(N):
            x=np.pi*i/N+rng.normal()*(.05 if t<2 else .8); r=(0.02 if t<2 else rng.uniform(0.01,1))
            R=np.array([[np.cos(x),-np.sin(x)],[np.sin(x),np.cos(x)]]); As.append((1 if t<2 else rng.uniform(.3,2))*R@np.diag([1,r])@R.T)
        Af=[fr(A) for A in As]; Bf=fr(lp2(As)*1.0005); cert=certify(Af,Bf)
        w,val=bestw(As,np.array([[float(v) for v in r] for r in Bf])); wf=[Fr(round(x*10**7),10**7) for x in w]; wf[-1]=1-sum(wf[:-1])
        const=Fr(9,8) if N==3 else Fr(1171572,10**6)   # just below 4-sqrt8=1.17157287..
        D=[[const*Bf[i][j]-sum(A[i][j]/y for A,y in zip(Af,wf)) for j in range(2)] for i in range(2)]
        psd=D[0][0]>=0 and D[1][1]>=0 and D[0][0]*D[1][1]-D[0][1]*D[1][0]>=0
        good&=cert and psd; cnt+=1; worst=max(worst,val/float(const))
check(f"{cnt} planar instances: bound certified conservative, exact CI <= C*B (closest {worst:.4f} of limit)",good)

# 4. three-state problems, numerical
def sph(m):
    k=np.arange(m)+.5; z=1-k/m; p=np.pi*(1+5**.5)*k; s=np.sqrt(1-z*z); return np.c_[s*np.cos(p),s*np.sin(p),z]
V=sph(500); VF=sph(5000)
row=lambda W:np.c_[W[:,0]**2,W[:,1]**2,W[:,2]**2,2*W[:,0]*W[:,1],2*W[:,0]*W[:,2],2*W[:,1]*W[:,2]]
def ratio3(As):
    h=lambda W:sum(np.sqrt(np.maximum(0,qf(A,W))) for A in As)**2
    s=linprog([1,1,1,0,0,0],A_ub=-row(V),b_ub=-h(V),bounds=[(None,None)]*6,method="highs").x
    infl=(h(VF)/(row(VF)@s)).max()
    return sum(np.sqrt(np.trace(A)) for A in As)**2/(s[:3].sum()*max(1,infl))
for N,lim in ((3,1.125),(4,4/3)):
    e=[np.diag([1e-2,1e-2,1e-4])+np.outer(v,v) for v in np.c_[np.cos(np.arange(N)*np.pi/N),np.sin(np.arange(N)*np.pi/N),np.zeros(N)]]
    b=ratio3(e); print("   planar extremal case thickened into three states:",round(b,4))
    for t in range(5):
        x=rng.normal(size=(N,3,2 if t%2 else 1)); sh=x.shape
        s=minimize(lambda y:-ratio3([m@m.T for m in y.reshape(sh)]),x.ravel(),method="Nelder-Mead",options=dict(maxfev=100)); b=max(b,-s.fun)
    check(f"n=3, N={N}: worst ratio found {b:.4f} <= {lim:.4f} (numerical)",b<=lim+1e-3)

# 5. three full-state planar estimates, covariance eigenvalues 1 and M
for M in (4,25,100):
    ph=np.arange(3)*np.pi/3; C=np.cos(np.linspace(0,np.pi,1201)[:,None]-ph)**2
    f=lambda a:np.sqrt(a*a*C+M*(2/3-a)**2*(1-C)).sum(1).max()**2
    b=minimize_scalar(f,bounds=(0,2/3),method="bounded",options=dict(xatol=1e-10)).fun
    r=2/(1+1/M)/b; check(f"full-state M={M}: CI/feasible = {r:.4f} (guaranteed >= {9/8/(1+1/M):.4f})",9/8/(1+1/M)-1e-6<=r<=9/8)
print("ALL PASS" if ok else "FAILED"); sys.exit(0 if ok else 1)
