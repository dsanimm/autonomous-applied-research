"""Checks for paper.tex. NumPy/SciPy only, about a minute, one thread.  Exit code 1 if any check fails.
python -B verify.py            normal run
python -B verify.py --plant    replaces (b0+sigma) by (b0-sigma) in Theorem 1, i.e. R-1/2 by R+1/2; must fail"""
import math,os,sys
for k in('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.optimize import minimize
from scipy.special import erf,erfcx
from scipy.stats import norm
PLANT='--plant' in sys.argv;bad=[]
def ck(name,ok,info=''):
    print('ok  ' if ok else 'FAIL',name,info,flush=True)
    if not ok:bad.append(name)
# ---- the main statement (Theorem 1): [P(theta)-P(inf)]/e -> phi(b0)[trB-(b0+sg)g2], trB=tr(K^-1 J'J), e=c/theta^2
def coef(b0,sg,trB,g2):return norm.pdf(b0)*(trB-(b0+(-sg if PLANT else sg))*g2)
def switchF(V,R):return np.exp(np.log(1+V*V)*(R+(.5 if PLANT else -.5)))      # Corollary 1, lognormal
# ---- toe circles of a slope of height 1: toe (0,0), crest (f,1), entry (X,1), arc rise/chord k
GX,GW=np.polynomial.legendre.leggauss(40);GX=(GX+1)/2;GW=GW/2
def arc(p,q=GX):
    X,k=p;c=np.hypot(X,1);r=c*(1+4*k*k)/(8*k);hw=2*np.arctan(2*k)
    a=X/2-(r-k*c)/c;b=.5+X*(r-k*c)/c;t=np.arctan2(-b,-a)+2*hw*q
    return a,b,r,hw,np.array([a+r*np.cos(t),b+r*np.sin(t)])
def lnN(p,f,g=(0.,0.)):                     # ln of F for strength exp(g.s) and gamma*H=1
    a,b,r,hw,P=arc(p);X=p[0]
    S=lambda x0,x1,u,v:(v*x1**3/3+(u-v*a)*x1*x1/2-u*a*x1)-(v*x0**3/3+(u-v*a)*x0*x0/2-u*a*x0)
    A=lambda x:b*(x-a)**2/2+max(r*r-(x-a)**2,0)**1.5/3
    M=S(0,f,0,1/f)+S(f,X,1,0)-(A(X)-A(0))
    return np.log(2*hw*r*r/M*(np.exp(g[0]*P[0]+g[1]*P[1])@GW)) if M>0 else 9.
def best(f,g=(0.,0.),x0=None):
    fun=lambda p:lnN(p,f,g) if p[1]>.01 and p[0]>f else 9.
    return min((minimize(fun,s,method='Nelder-Mead',options=dict(xatol=1e-10,fatol=1e-15,maxiter=4000)) for s in([x0] if x0 is not None else [(f+d,k) for d in(.4,.8) for k in(.1,.2)])),key=lambda r:r.fun)
def geometry(deg,asp=1.):
    f=1/np.tan(np.radians(deg));o=best(f);p=o.x;h=1e-3;E=np.eye(2)*h;sc=np.array([1/asp,1.])
    H=np.array([[(lnN(p+E[i]+E[j],f)-lnN(p+E[i]-E[j],f)-lnN(p-E[i]+E[j],f)+lnN(p-E[i]-E[j],f))/4/h/h for j in(0,1)]for i in(0,1)])
    m=lambda q:(arc(q)[4]@GW)*sc;J=np.array([(m(p+e)-m(p-e))/2/h for e in E]).T
    Q=arc(p)[4]*sc[:,None];g2=((Q-m(p)[:,None])**2).sum(0)@GW;return f,o,H,J,g2,np.trace(J@np.linalg.solve(H,J.T))/g2
tab={}
for deg,inv,R1,R5 in((90,.2610,1.594,.309),(75,.2191,1.587,.437),(60,.1906,1.578,.659),(45,.1704,1.567,1.063)):
    f,o,H,J,g2,R=geometry(max(deg,1e-9) if deg<90 else 89.9999999);Ra=geometry(deg if deg<90 else 89.9999999,5.)[5];tab[deg]=(f,o,H,J,g2,R)
    ck(f'slope {deg}: stability number, R at length ratio 1 and 5',abs(np.exp(-o.fun)-inv)<2e-4 and abs(R-R1)<.002 and abs(Ra-R5)<.002,f'{np.exp(-o.fun):.4f} {R:.3f} {Ra:.3f}')
f,o,H,J,g2,R=tab[60];h=.02                     # Corollary 2: R-1=-Laplacian of ln F(g)/g2, from five factors of safety
lap=sum(best(f,(h*a,h*b),o.x).fun for a,b in((1,0),(-1,0),(0,1),(0,-1)));lap=(lap-4*o.fun)/h/h
ck('five-run formula gives the same R (60 deg)',abs(1-lap/g2-R)<.005,f'{1-lap/g2:.4f} against {R:.4f}')
ck('switch factors of safety, 60 deg, V=0.3,0.5,1',np.allclose([switchF(V,R) for V in(.3,.5,1.)],[1.097,1.272,2.111],atol=.002))
def se(t,h):                                   # standard error when draws come in blocks (z,-z) of h each: use the independent pair means
    a=t.reshape(-1,2,h).mean(1).ravel();return a.std(ddof=1)/a.size**.5
# ---- low-variance simulation: P(Y_0<=threshold) averaged over the field given Y_0
rng=np.random.default_rng(5)
def simulate(P,w,b,c0,th,sg,n=6000):
    """P: nodes (paths,q,2); b: index of each path; c0: number of the critical path. squared-exponential correlation."""
    m,q,_=P.shape;X=P.reshape(-1,2);G=X@X.T;d=np.diag(G);C=np.exp(-(d[:,None]+d-2*G)/th**2)
    cz=C[:,c0*q:(c0+1)*q]@w;v=w@cz[c0*q:(c0+1)*q];c=(cz/v).reshape(m,q)
    lam,Q=np.linalg.eigh(C-np.outer(cz,cz)/v);k=lam>1e-12;A=Q[:,k]*np.sqrt(lam[k]);T=[]
    for _ in range(n//500):
        z=rng.standard_normal((k.sum(),250));Z=(A@np.c_[z,-z]).reshape(m,q,-1)
        if sg==0:
            cm=c@w;T.append(((-b[:,None]-np.einsum('mqn,q->mn',Z,w))/cm[:,None]).max(0));continue
        lo=np.full(500,-9.);hi=np.full(500,9.);EZ=np.exp(sg*Z)
        for _ in range(30):
            y=(lo+hi)/2;f=((b[:,None]+np.log(np.einsum('mqn,q,mqn->mn',np.exp(sg*c[:,:,None]*y),w,EZ))/sg).min(0)<0);lo=np.where(f,y,lo);hi=np.where(f,hi,y)
        T.append((lo+hi)/2)
    t=norm.cdf(np.concatenate(T)/np.sqrt(v))
    return t.mean(),se(t,250)
q8,w8=np.polynomial.legendre.leggauss(8);q8=(q8+1)/2;w8=w8/2
# Theorem 1 on toe circles, 60 deg, lognormal, both signs of the coefficient
Linv=np.linalg.inv(np.linalg.cholesky(H)).T
for V,F,th in((.5,1.1,3.),(.5,1.5,3.),(1.,1.5,4.),(1.,2.6,4.)):
    sg=np.sqrt(np.log(1+V*V));b0=np.log(F)/sg-sg/2
    u=[(0.,0.)]+[(r*np.cos(a),r*np.sin(a)) for r in np.array([.15,.35,.6,.9,1.25,1.7])*2*sg**.5*g2**.5*1.5/th/sg**.5*sg for a in np.arange(8)*np.pi/4+.3*r]
    ps=[o.x+Linv@np.array(z) for z in u];ps=[p for p in ps if p[1]>.03 and p[0]>f+.02]
    P=np.array([arc(p,q8)[4].T for p in ps]);b=b0+np.array([lnN(p,f)-o.fun for p in ps])/sg
    m,s=simulate(P,w8,b,0,th,sg);pr=coef(b0,sg,sg*R*g2,g2)/th**2;dv=m-norm.sf(b0)
    ck(f'Theorem 1, 60 deg toe circles, V={V} F={F} theta={th}',abs(dv-pr)<.25*abs(pr)+3*s and dv*pr>0,f'simulated {dv:+.5f} (se {s:.5f}), predicted {pr:+.5f}')
# Theorem 1 on parallel lines of length 1 (g2=1/12, trB=1/kappa)
for b0,sg,bk in((1.,.8326,8.),(1.,.8326,3.),(1.,0.,8.),(2.,0.,16.)):
    kap=bk/b0;th=5.;x=np.r_[0,np.linspace(-1,1,40)*6/(th*kap)];P=np.stack([np.repeat(x[:,None],8,1),np.tile(q8,(41,1))],2)
    m,s=simulate(P,w8,b0+kap*x*x/2,0,th,sg);pr=coef(b0,sg,1/kap,1/12)/th**2;dv=m-norm.sf(b0)
    ck(f'Theorem 1, lines beta={b0} sigma={sg} beta*kappa={bk}',abs(dv-pr)<.2*abs(pr)+3*s and dv*pr>0,f'simulated {dv:+.5f} ({s:.5f}), predicted {pr:+.5f}')
# ---- Theorem 2: two parallel lines, index gap lambda*s, exact bivariate probability
def two(b1,b2,v,r):                            # P(Y1<=-b1 or Y2<=-b2), variance v, correlation r
    y,wy=np.polynomial.legendre.leggauss(400);lo=-b1/np.sqrt(v);y=(y+1)/2*(9-lo)+lo;wy=wy/2*(9-lo)
    return norm.cdf(lo)+wy@(norm.pdf(y)*norm.cdf((-b2/np.sqrt(v)-r*y)/np.sqrt(1-r*r)))
for b0 in(.5,2.):
    for lam in(0.,1.):
        th=400.;t=1/th;v=np.sqrt(np.pi)*erf(t)/t+np.expm1(-t*t)/t**2;r=np.exp(-t*t);s=np.sqrt(2*v*(1-r))
        ex=(two(b0,b0+lam*s,v,r)-norm.sf(b0))/s;pr=norm.pdf(b0)*(norm.pdf(lam)-lam*norm.sf(lam))
        ck(f'Theorem 2, beta={b0} gap {lam}s',abs(ex/pr-1)<.03,f'{ex:.5f} limit {pr:.5f}')
# ---- Theorem 3, step (iii): inequality (6) on 0.75<=t<=12, in whole-number arithmetic rounded to the safe side (from the second reader's check)
# On [a/400,(a+1)/400] it is enough that h(U)>U((a+1)/400)^2/12 with U>=v(a/400), because h and v both decrease.
TEN=10**90
up=lambda a,b:-(-a//b)                         # a/b rounded up; // rounds down
def vupper(a,b):                               # upper bound of TEN*v(a/b): series of v to degree 500 in t^2, which overestimates because 500 is even
    lo=hi=0
    for j in range(500,-1,-1):
        c=(2*j+1)*(2*j+2);den=b*b*(j+1);lo,hi=2*TEN//c-up(a*a*hi,den),up(2*TEN,c)-a*a*lo//den
    return hi
worst=10**9
for a in range(300,4800):
    U=vupper(a,400);z=TEN-math.isqrt(U*TEN)-1;term=acc=z      # z<=1-sqrt(U);  on [0,z] w-w^2/2>=w(1-z/2), exponential series to degree 14
    for j in range(1,15):term=term*z*(2*TEN-z)//(2*TEN*U*(j+1));acc+=term
    worst=min(worst,12*acc*160000*10**6//(U*(a+1)**2)) if 0<U<TEN else 0
ck('inequality (6) on [0.75,12], exact integer bounds on 4500 intervals',worst>10**6,f'smallest ratio of the two sides at least {worst/1e6:.6f}')
def Vt(t):return np.sqrt(np.pi)*erf(t)/t+np.expm1(-t*t)/t**2
Mi=lambda a:np.sqrt(np.pi/2)*erfcx(a/np.sqrt(2))
def hV(v):l=1/np.sqrt(v);return (Mi(1.)*np.exp((l*l-1)/2)-Mi(l))/l
t=np.geomspace(.3,40,4001);rel=hV(Vt(t))/(Vt(t)*t**2/12)-1
ck('inequality (6) at single points 0.3<t<40, double precision (illustration)',rel.min()>0,f'smallest relative margin {rel.min():.3f}')
xg,wg=np.polynomial.legendre.leggauss(80);qh=lambda v:(1-np.sqrt(v))/2*(wg@np.exp(((xg+1)/2*(1-np.sqrt(v))-((xg+1)/2*(1-np.sqrt(v)))**2/2)/v))
ck('closed forms of h and V',max(abs(hV(Vt(a))/qh(Vt(a))-1) for a in(.75,2.,6.,12.))<1e-9 and all(abs(Vt(a)/(wg@((1-(xg+1)/2)*np.exp(-(a*(xg+1)/2)**2)))-1)<1e-9 for a in(.75,2.,6.,12.)))
# Theorem 3 by simulation at all lengths; the Rice bound itself
def lines(th,b0,kap,n=20000,m=161):
    v=Vt(1/th);X=min(6/np.sqrt(kap*b0),14/(th*kap)) if b0>=1 else 6/np.sqrt(kap);x=np.linspace(-X,X,m);c=np.exp(-x*x/th**2)
    lam,Q=np.linalg.eigh(np.exp(-(x[:,None]-x)**2/th**2)-np.outer(c,c));k=lam>1e-13;A=Q[:,k]*np.sqrt(lam[k]*v);z=rng.standard_normal((k.sum(),n//2))
    T=norm.cdf(((-(b0+kap*x*x/2)[:,None]-A@np.c_[z,-z])/c[:,None]).max(0)/np.sqrt(v))/norm.sf(b0);return T.mean(),se(T,n//2)
for b0 in(1.,2.,3.):
    for bk in(10.,12.,15.):
        r=[lines(th,b0,bk/b0) for th in(.3,.6,1.,2.,4.)];top=max(a-3*s for a,s in r);ck(f'Theorem 3, beta={b0} beta*kappa*L^2={bk}',top>1 if bk<12 else all(a<1+3*s for a,s in r),' '.join(f'{a:.4f}' for a,s in r))
r=lines(.04,.2,12.24/.2,m=321);ck('rule fails at beta=0.2, 12.24',r[0]-5*r[1]>1,f'{r[0]:.3f}')
# exponential correlation, Corollary 3(ii): small excess at beta=1, kappa=24, theta=20; line-mean covariance by graded quadrature
def expo(th,b0,kap,n=40000,m=60):
    ed=np.r_[0,np.geomspace(1e-9,1,40)];gg,ww=np.polynomial.legendre.leggauss(8);dd=np.diff(ed)[:,None]
    u=(ed[:-1,None]+dd*(gg+1)/2).ravel();ww=(dd*ww/2).ravel()*2*(1-u);p=np.geomspace(4e-4,4.,m)*min(7/np.sqrt(kap*b0),15/(th*kap)**.5)/4;x=np.r_[-p[::-1],0,p]
    C=np.exp(-np.sqrt(u*u+((x[:,None]-x)**2)[...,None])/th)@ww;v=C[m,m];c=C[m]/v;lam,Q=np.linalg.eigh(C-np.outer(C[m],C[m])/v);A=Q*np.sqrt(np.maximum(lam,0));T=[]
    for _ in range(n//4000):
        z=rng.standard_normal((len(x),2000));T.append(norm.cdf(((-(b0+kap*x*x/2)[:,None]-A@np.c_[z,-z])/c[:,None]).max(0)/np.sqrt(v)))
    T=np.concatenate(T)/norm.sf(b0);return T.mean(),se(T,2000)
r=expo(20.,1.,24.);ck('exponential correlation, beta=1, kappa=24, theta=20: small excess',1<r[0]-3*r[1] and r[0]<1.004,f'{r[0]:.5f} ({r[1]:.5f})')
print('planted error' if PLANT else 'normal run','-','FAILED: '+str(len(bad)) if bad else 'all checks passed');sys.exit(bool(bad))
