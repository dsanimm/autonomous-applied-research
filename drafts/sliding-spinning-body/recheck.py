"""Check of README.md, independent of verify.py.
Part 1 is a computer-assisted proof (mpmath interval arithmetic) of the sharp radius ratio. Part 2: direct quadrature."""
import sys, numpy as np, mpmath as mp
from mpmath import iv
iv.dps=25; mp.mp.dps=25; bad=0
def chk(n,c,*i):
    global bad; bad+=not c; print('PASS' if c else 'FAIL',n,*i,flush=True)
# ---- 1. U(t)=A+sqrt(C), t=ln u, A=u e'/e. ODE gives C=A^2+h, h=(u/4-A)/(1-u), dA/dt=h-A^2+A. Show U''>0 on the needed range.
N=170; c=[iv.mpf(1)]
for n in range(N): c.append(c[-1]*(iv.mpf(2*n-1)/(2*n+2))**2)      # exact rationals enclosed; c_n decreasing, n c_n decreasing for n>=1
def Apt(u):                                                       # enclosure of A at a point, tail of the series bounded
    u=iv.mpf(u); s0=s1=iv.mpf(0)
    for n in range(N-1,-1,-1): s0=s0*u+c[n]; s1=s1*u+n*c[n]
    T=u**N/(1-u); return (s1+iv.mpf([0,(N*c[N]*T).b]))/(s0+iv.mpf([0,(c[N]*T).b]))
def parts(u,A):
    w=1-u; k=u/4-A; h=k/w; A1=h-A*A+A; C=A*A+h
    h1=(u/4-A1)/w+u*k/w**2
    A2=h1-2*A*A1+A1
    h2=(u/4-A2)/w+2*u*(u/4-A1)/w**2+u*k/w**2+2*u*u*k/w**3
    C1=2*A*A1+h1; C2=2*A1*A1+2*A*A2+h2; r=iv.sqrt(C)
    return A+r, A1+C1/(2*r), A2+C2/(2*r)-C1*C1/(4*r**3), C
# the hand-made derivatives, against numerical differentiation at 40 digits
mp.mp.dps=40; cm=[mp.binomial(mp.mpf(1)/2,n)**2 for n in range(500)]
def Um(t):
    u=mp.e**t; s0=sum(a*u**n for n,a in enumerate(cm)); s1=sum(n*a*u**n for n,a in enumerate(cm)); s2=sum(n*(n-1)*a*u**n for n,a in enumerate(cm)); A=s1/s0; return A+mp.sqrt(A*A+s2/s0)
dm=0
for u in (.25,.45,.8):
    p=parts(iv.mpf(u),Apt(u)); dm=max(dm,*(abs(mp.mpf(p[k].mid)-mp.diff(Um,mp.log(mp.mpf(u)),k)) for k in (0,1,2)))
chk('formulas for U, U\', U\'\' (from the series definition, by differences)',dm<1e-12,mp.nstr(dm,3))
us=mp.findroot(lambda u:Um(mp.log(u))-mp.mpf(1)/4,.45); lo,hi=mp.mpf('0.44983408'),mp.mpf('0.44983410')
ok=parts(iv.mpf(lo),Apt(lo))[0].b<.25 and parts(iv.mpf(hi),Apt(hi))[0].a>.25
chk('u* enclosed',ok,'1/u* in [%s, %s]'%(mp.nstr(1/hi,10),mp.nstr(1/lo,10)),'value',mp.nstr(1/us,12))
v1=mp.mpf('.83'); chk('U(0.83)>1/2',parts(iv.mpf(v1),Apt(v1))[0].a>.5)
v0=mp.mpf('.2437'); chk('0.2437 < u*^2/0.83',v0<lo**2/v1)
def prove(a,b,Aa,Ab,depth=0):
    p=parts(iv.mpf([a,b]),iv.mpf([Aa.a,Ab.b]))                     # A increases with u
    if p[3].a>0 and p[2].a>0: return p[2].a,1
    if depth>14: return mp.mpf(-1),1
    m=(a+b)/2; Am=Apt(m); x=prove(a,m,Aa,Am,depth+1); y=prove(m,b,Am,Ab,depth+1); return min(x[0],y[0]),x[1]+y[1]
E=[v0+(v1-v0)*k/200 for k in range(201)]; E[0],E[-1]=v0,v1; AE=[Apt(x) for x in E]; mn=mp.inf; cells=0
for k in range(200): r=prove(E[k],E[k+1],AE[k],AE[k+1]); mn=min(mn,r[0]); cells+=r[1]
chk('U convex in ln u on [0.2437,0.83], interval arithmetic',mn>0,'cells',cells,'lower bound',mp.nstr(mp.mpf(mn),4))
# ---- 2. direct quadrature of ring forces, no elliptic functions
t=(np.arange(3000)+.5)*2*np.pi/3000; ct=np.cos(t)
def FT(x,r,m):                       # sliding x, spin 1, friction force and torque per unit load
    F=T=0.
    for a,q in zip(r,m): s=np.sqrt(x*x+a*a+2*x*a*ct)+1e-300; F+=q*((x+a*ct)/s).mean(); T+=q*a*((a+x*ct)/s).mean()
    return F,T
G=lambda x,r,m:(lambda f:x*f[1]/f[0])(FT(x,r,m))
def split(rho):                      # the load split of the proof, at X=a
    a=1/rho; d=1e-4; e=lambda u:np.sqrt(1+u+2*np.sqrt(u)*ct).mean()
    def AC(u): f=[e(u*np.exp(j*d)) for j in (-1,0,1)]; A=(f[2]-f[0])/(2*d)/f[1]; return f[1],A,A*A-A+(f[2]-2*f[1]+f[0])/d**2/f[1]
    (e1,_,C1),(e2,_,C2)=AC(1/a),AC(a); w=np.array([1/(C1**.5*a*e1),1/(C2**.5*e2)]); return [a,1.],w/w.sum()
for rho,want in ((2.24,True),(2.3,True),(2.20,False)):
    r,m=split(rho); x0=r[0]**.5; up=G(x0*1.0005,r,m)-G(x0*.9995,r,m); chk(f'two rings, ratio {rho}: rises at X=a is {want}',(up>0)==want,'inner share %.3f'%m[0],'%.2e'%up)
def run(x0,r,m,k2,T):                # d ln(x)/d(-ln w) = k^2-scaled force balance; x = sliding/spinning
    from scipy.integrate import solve_ivp
    f=lambda _,y:(lambda g:[k2*g[0]/g[1]*(-1)+np.exp(y[0])])(FT(np.exp(y[0]),r,m))
    f=lambda _,y:(lambda x:(lambda g:[1-k2*g[0]/(x*g[1])])(FT(x,r,m)))(np.exp(y[0]))
    return np.exp(solve_ivp(f,(0,T),[np.log(x0)],rtol=1e-8,atol=1e-10,max_step=1).y[0,-1])
a,b=run(.1,[.1,1],[.2,.8],.5,300),run(.3,[.1,1],[.2,.8],.5,300); chk('worked example: limits 0.097 and 1.345',abs(a-.0972)<2e-4 and abs(b-1.3451)<3e-4,a,b)
s=(np.arange(3000)+.5)/3000; r=s**2; w=np.arccosh(1/r)*r*2*s; w/=w.sum()
def Gc(x): # elastic cone by rings
    F=T=0.; 
    for j in range(0,3000,500):
        R=r[j:j+500,None]; z=np.sqrt(x*x+R*R+2*x*R*ct[None,:1500]); F+=(w[j:j+500]*((x+R*ct[:1500])/z).mean(1)).sum(); T+=(w[j:j+500]*(R[:,0]*((R+x*ct[:1500])/z).mean(1))).sum()
    return x*T/F
X=np.linspace(.14,.21,15); g=max(Gc(x) for x in X); chk('elastic cone window 3.55% of k^2 (1/3 to 0.3452)',abs(g*3-1.0355)<4e-4,g)
# D_0 on [0,1] has no X^(3/2) term: series against direct disk integral
cf=np.array([float(x) for x in cm[:400]]); n=np.arange(400)
q,wq=np.polynomial.legendre.leggauss(400); ph=(np.arange(2000)+.5)*np.pi/2000
def D0(x): l=x*np.cos(ph)+np.sqrt(1-x*x*np.sin(ph)**2); l2=-x*np.cos(ph)+np.sqrt(1-x*x*np.sin(ph)**2); return ((l**3+l2**3)/3).mean()/2
chk('uniform disk: series sum c_n X^n/(3-2n) = direct integral',max(abs(D0(x)-(cf*x**(2*n)/(3-2*n)).sum()) for x in (.1,.4,.7,.9))<1e-10)
print('FAILED' if bad else 'ALL PASS'); sys.exit(bool(bad))
