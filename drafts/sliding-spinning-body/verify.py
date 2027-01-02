"""Re-check of README.md / proof.md. Needs NumPy, SciPy. Exit code 1 on failure."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from lib import d012,ring
ok=True; pi=np.pi
def chk(n,c,*i):
    global ok; ok&=bool(c); print('PASS' if c else 'FAIL',n,*i,flush=True)
# ---------- 0. ring function e(u): elliptic formula against direct averaging, series, ODE, duality
th=(np.arange(4000)+.5)*2*pi/4000
def direct(X): x=X**.5; z=np.sqrt(1+X+2*x*np.cos(th)); return z.mean(),((x+np.cos(th))/z).mean()/(2*x)
us=np.r_[np.linspace(.02,.97,40),np.linspace(1.03,30,60)]
e,e1,e2=d012(us); dd=np.array([direct(u) for u in us])
chk('e, e\' against direct angular averages',abs(dd[:,0]-e).max()<1e-9 and abs(dd[:,1]-e1).max()<1e-9)
chk('ODE u(1-u)e\'\'+e\'-e/4=0',abs(us*(1-us)*e2+e1-e/4).max()<1e-10)
N=200000; n=np.arange(N); c=np.ones(N); c[1:]=np.cumprod(((n[:-1]-.5)/(n[:-1]+1))**2)
S=lambda f:float(np.sum(c*f))
chk('sum c=4/pi, sum nc=1/pi',abs(S(1.)-4/pi)<1e-8 and abs(S(n*1.)-1/pi)<1e-5)
# ---------- 1. Theorem 1 (nondecreasing pressure)
M=400; g=c[:M]/(3-2*n[:M]); cf=c[:M]; k=n[:M]
dg=(k[1:]*g[1:]); dc=(k[1:]*cf[1:]); d2=(k[2:]*(k[2:]-1)*g[2:])
Nc=np.convolve(dg,dc)[:M-2]+np.convolve(d2,cf)[:M-2]
chk('series of N: N_0=1/32, all later coefficients negative',abs(Nc[0]-1/32)<1e-12 and Nc[1:].max()<0)
big=c; D1=S(n/(3-2*n)); D2=S(n*(n-1)/(3-2*n)); chk('N(1)=0',abs(D1/pi+D2*4/pi)<2e-5,D1-2/(3*pi),D2+1/(6*pi))
gx,gw=np.polynomial.legendre.leggauss(60); tt=(gx+1)/2; gg=tt**4*(35-84*tt+70*tt*tt-20*tt**3); dgg=140*tt**3*(1-tt)**3*gw/2
def nodes(X,a=0.,b=1.,extra=()):
    s=X**.5; p=sorted({a,b,*[q for q in (s/16,s/4,s/2,s,2*s,4*s,16*s,64*s,*extra) if a<q<b]})
    return (np.concatenate([l+(h-l)*gg for l,h in zip(p[:-1],p[1:])]),np.concatenate([(h-l)*dgg for l,h in zip(p[:-1],p[1:])]))
def body(p,X,a=0.,extra=()):
    r,w=nodes(X,a,1.,extra); m=w*r*p(r); return [float(np.dot(m,q)) for q in ring(r,X)]
mn=9
for X in np.linspace(.01,.995,40):
    kap=d012(X)[1]/d012(X)[0]
    for a in np.linspace(0,.98,50):
        D=body(lambda r:1.+0*r,X,a); mn=min(mn,(D[2]+kap*D[1])/D[1],(D[1]-kap*D[0])/D[1])
chk('annuli: D\'\'+kappa D\'>=0 and D\'>=kappa D',mn>0,mn)
rng=np.random.default_rng(1); Xg=np.r_[np.logspace(-4,-.02,70),np.logspace(-.015,2,40)]
ed=np.r_[0,np.linspace(.02,.98,25)]; T=np.array([[body(lambda r:1.+0*r,X,a)[:2] for X in Xg] for a in ed]); R1=np.array(ring(1.,Xg)[:2]).T; bad=0
for _ in range(1000):
    v=rng.random(26)**rng.integers(1,30)*(rng.random(26)<rng.random()); v[rng.integers(26)]+=.1
    D=np.tensordot(v,T,1)+rng.choice([0,0,1,10])*rng.random()*R1; G=D[:,0]/(2*D[:,1])-Xg; bad+=np.diff(G).max()>0
chk('1000 random nondecreasing pressures: ratio function decreasing',bad==0)
# ---------- 2. Hertz pressure: closed form, and published uniform-disk ratio
hz=lambda r:np.sqrt(np.maximum(1-r*r,0))
chk('Hertz closed form for X<1',max(abs(body(hz,X)[0]/body(hz,X)[1]-(4+4*X-X*X/2)/(4-X)) for X in (.05,.3,.6,.95))<1e-6)
G=lambda p,X,a=0.,x=():(lambda D:D[0]/(2*D[1])-X)(body(p,X,a,x))
r0=brentq(lambda q:G(lambda r:1.+0*r,q*q)-.5,.3,.95); chk('published uniform-disk ratio 0.653',abs(r0-.653)<5e-4,r0)
# ---------- 3. spin-or-slide criterion, radius ratio phi^4
a0=((1+5**.5)/2)**-4; f=lambda a:(lambda m:((1+a)*m-a)*(1+a-m)/a-4*m)((1-a+a*a)/(2*(1+a)))
chk('critical ratio phi^4',abs(f(a0))<1e-9 and f(.99*a0)>0>f(1.01*a0),1/a0)
q=rng.random((20000,6)); W=rng.dirichlet(np.ones(6)*.3,20000); rr=a0+(1-a0)*np.where(q<.4,0,np.where(q>.6,1,q))
chk('random loads inside phi^4 never meet criterion',((W*rr**2).sum(1)*(W/rr).sum(1)-4*(W*rr).sum(1)).max()<1e-9)
# ---------- 4. radius ratio 2.223
def U(u): d,x,y=d012(u); A=u*x/d; return A+np.sqrt(A*A+u*u*y/d)
us_=brentq(lambda u:float(U(u))-.25,.2,.8); A=us_*d012(us_)[1]/d012(us_)[0]
chk('threshold',abs(1/us_-2.22304)<1e-5 and abs(A-(5*us_-1)/(8*(1+us_)))<1e-10,1/us_)
a=1/2.2230; s=np.linspace(2*np.log(a),0,2000001)[1:-1]; low=np.inf
v=np.exp(s); Uv=U(v)                       # U increasing: on each cell use the left end of both arguments
Ur=Uv[::-1]                                # U(a^2/v) on the same grid (grid symmetric in log v)
low=(Uv[:-1]+Ur[1:]).min(); chk('U(v)+U(a^2/v)>1/2 on every cell, ratio 2.2230',low>.5 and np.all(np.diff(Uv)>-1e-13) and Uv[-1]>.5,low-.5,'U at grid end',Uv[-1])
bad=0
for _ in range(1500):
    m=rng.integers(2,7); r=1/2.2230+(1-1/2.2230)*np.where(rng.random(m)<.6,rng.integers(0,2,m),rng.random(m)); w=rng.dirichlet(np.ones(m)*.5)
    X=np.linspace(.1,1.1,120); D=sum(w_*np.array(ring(r_,X)) for w_,r_ in zip(w,r)); bad+=np.diff(D[0]/(2*D[1])-X).max()>1e-13
chk('1500 random ring sets within ratio 2.223',bad==0)
def tworing(a,X): # inner-load fractions w for which G increases at X
    P=np.array(ring(a,X));Q=np.array(ring(1.,X)); # w^2 x + w(1-w) y+(1-w)^2 z <0
    x=P[0]*P[2]+P[1]**2; z=Q[0]*Q[2]+Q[1]**2; y=P[0]*Q[2]+Q[0]*P[2]+2*P[1]*Q[1]; D=y*y-4*x*z
    if y>=0 or D<=0: return None
    t=[(-y-s_*D**.5)/(2*x) for s_ in (1,-1)]; return [q/(1+q) for q in t]
chk('two rings of ratio 2.2231 (X=a): some load split fails; 2.2229: none',tworing(1/2.2231,1/2.2231) is not None and all(tworing(1/2.2229,X) is None for X in np.linspace(.21,.99,800)),tworing(1/2.2231,1/2.2231))
print('  radius ratio -> inner-load share range with two outcomes; widest k^2 window (max/min) and its share')
for rho in (2.3,2.5,3,4,6,10):
    a=1/rho; L=[t for X in np.linspace(a*a,1,6001)[1:-1] if (t:=tworing(a,X))]; lo=min(t[0] for t in L);hi=max(t[1] for t in L); best=(0,0)
    X=np.linspace(a*a,1,3001)[1:-1]
    for w in np.linspace(lo,hi,60)[1:-1]:
        D=w*np.array(ring(a,X))+(1-w)*np.array(ring(1.,X)); g_=D[0]/(2*D[1])-X
        j=np.where(np.diff(g_)>0)[0]
        if len(j): best=max(best,(g_[j[-1]+1]/g_[j[0]],w))
    print('   %.1f  %.3f..%.3f  %.4f at %.2f'%(rho,lo,hi,*best))
# ---------- 5. pressures falling linearly / logarithmically from the centre
cone=lambda r:1-r
b=[body(cone,X) for X in (1e-7,1e-6,1e-5)]
chk('cone 1-r: D\'\' ~ -(1/64) ln(1/X)',abs((b[0][2]-b[1][2])/(-np.log(10)/64)-1)<.02 and all(x[0]*x[2]+x[1]**2<0 for x in b))
ec=lambda r:np.arccosh(1/np.maximum(r,1e-300))
Xs=np.logspace(-7,0,300); g_=np.array([G(ec,X) for X in Xs]); i=g_.argmax()
chk('elastic cone: G rises from 1/3',abs(g_[0]-1/3)<1e-3 and g_[i]>.344,'max %.5f at ratio %.3f'%(g_[i],Xs[i]**.5))
g1=np.array([G(cone,X) for X in np.logspace(-6,-3,400)]); print('  cone 1-r relative window %.2g'%(g1.max()*3-1))
# ---------- 6. direct time integration (friction summed over angle, no elliptic functions)
def sim(ms,k2,e0):
    t=(np.arange(2000)+.5)*2*pi/2000;C=np.cos(t);s2=np.sin(t)**2
    def rhs(_,y):
        v,o=y;F=Q=0
        for q,r in ms:
            z=np.sqrt((v+o*r*C)**2+(o*r)**2*s2)+1e-300;F+=q*np.mean((v+o*r*C)/z);Q+=q*r*np.mean((o*r+v*C)/z)
        return [-F,-Q/k2]
    ev=lambda _,y:y[0]**2+k2*y[1]**2-1e-10; ev.terminal=True
    s=solve_ivp(rhs,(0,50),[e0,1.],events=ev,rtol=1e-8,atol=1e-12,max_step=.02); return s.y[0,-1]/s.y[1,-1]
GR=lambda ms,x:(lambda D:D[0]/(2*D[1])-x*x)(sum(q*np.array(ring(r,x*x)) for q,r in ms))
A_=[(.5,.05),(.5,1.)]; lo,hi=sim(A_,.15,.05),sim(A_,.15,.4); chk('half load on ring .05, k^2=.15: spin or slide',lo<1e-3 and hi>100,lo,hi,'divide at',brentq(lambda x:GR(A_,x)-.15,.06,.5))
B=[(.2,.1),(.8,1.)]; roots=[brentq(lambda x:GR(B,x)-.5,*z) for z in ((.05,.11),(.112,.4),(.7,3))]
lo,hi=sim(B,.5,.1),sim(B,.5,.3); chk('20% load on ring .1, k^2=.5: two finite ratios',abs(lo-roots[0])<5e-3 and abs(hi-roots[2])<5e-3,roots,lo,hi)
xs=np.linspace(.02,.9,800); gb=np.array([GR(B,x) for x in xs]); j=np.where(np.diff(gb)>0)[0]; print('  its k^2 window %.4f .. %.4f'%(gb[j[0]],gb[j[-1]+1]))
# elastic cone replaced by 60 rings of equal width, k^2=.34
re=(np.arange(200)+.5)/200; we=re*ec(re); we/=we.sum(); E=list(zip(we,re))
f0=[brentq(lambda x:G(ec,x*x)-.34,*z) for z in ((.005,.15),(.2,.6))]; print('  elastic cone k^2=.34: dividing ratio, attracting ratio',f0)
def simr(p,k2,e0,tmax=60): # exact scalar ratio equation in tau=-ln(omega)
    s=solve_ivp(lambda t,y:[(lambda D:2*y[0]*D[1]*(D[0]/(2*D[1])-y[0]**2-k2)/(D[0]-2*y[0]**2*D[1]))(body(p,max(y[0],1e-9)**2))],(0,tmax),[e0],rtol=1e-6,atol=1e-9); return s.y[0,-1]
x1,x2=simr(ec,.34,.03,300),simr(ec,.34,.5,300); chk('elastic cone two outcomes',x1<.02 and abs(x2-f0[1])<.02,x1,x2)
print('ALL PASS' if ok else 'FAILED'); raise SystemExit(0 if ok else 1)
