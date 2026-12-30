"""Re-checks the angle formulas (about 20 s). Exits nonzero on failure."""
import os,sys
os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
E8=np.exp(1j*np.pi/4); bad=[]
def ok(name,c,info=""):
    print("ok  " if c else "FAIL",name,info);
    if not c: bad.append(name)
def A(l): y=np.linspace(0,np.pi,400001)[1:-1]; return np.degrees(np.arctan((np.sin(y)/np.sinh(y+l)).max()))
def B(l): y=np.linspace(np.pi,2*np.pi,400001); return np.degrees(np.arctan((-np.sin(y)/np.sinh(y+l)).max()))
def lmono(Q): q=Q**.5; return np.log((q+1)/(q-1))
def pval(Q): q=Q**.5; b=(q-1)/np.tanh(np.pi/2); return 2*q/(b+np.sqrt(b*b+4*q))
def lany(Q): q=Q**.5; p=pval(Q); return np.log((q+p)/(q-p))
def ang(K,h):  # layers top->bottom, exact propagation, f=1
    W=1/np.sqrt(K[-1])+0j
    for j in range(len(h)-1,-1,-1):
        s=1/np.sqrt(K[j]); m=(W-s)/(W+s)*np.exp(-2*E8*np.minimum(h[j]*s,50)); W=s*(1+m)/(1-m)
    return 45-np.degrees(np.angle(W))
def fd(K,H,N=40000):
    """independent check: finite volumes for (K u')'=i u, K u'(0)=-1, u(H)=0, stretched grid"""
    x=np.linspace(0,1,N+1); z=H*(np.expm1(7*x)/np.expm1(7)); c=K(.5*(z[1:]+z[:-1]))/np.diff(z)
    v=np.zeros(N); v[1:]=.5*(z[2:]-z[:-2]); v[0]=.5*z[1]
    M=np.zeros((3,N),complex); M[1]=-c-1j*v; M[1,1:]-=c[:-1]; M[0,1:]=c[:-1]; M[2,:-1]=c[:-1]
    r=np.zeros(N,complex); r[0]=-1; u=solve_banded((1,1),M,r); return -np.degrees(np.angle(u[0]))
rng=np.random.default_rng(11)
c0=B(0.); ok("constants 43.403/46.597",abs(45-c0-43.403)<1e-3 and abs(np.tan(np.radians(45+c0))-1.05735)<2e-5,f"{45-c0:.5f} {45+c0:.5f}")
for Q in (1.01,2,10,100,1e4,1e8):
    a,b,t=A(lmono(Q)),B(lmono(Q)),A(lany(Q)); w=[0,0,0]; L=np.log(Q)
    for n in (2,3,5,9,17):
        S=30000; g=np.sort(rng.random((n,S))**rng.choice([.2,1,5],S),0); g[0]=0; g[-1]=1
        if n>2: g=np.where(rng.random((1,S))<.3,np.round(g),g)
        h=np.exp(rng.uniform(-7,1.5,(n-1,S)))
        K=np.exp(-L*g); d=45-ang(K,h*np.sqrt(K[:-1])); w[0]=max(w[0],(-d).max()-a); w[1]=max(w[1],d.max()-b)
        K=np.exp(L*g); d=ang(K,h*np.sqrt(K[:-1]))-45; w[0]=max(w[0],(-d).max()-a); w[1]=max(w[1],d.max()-b)
        g=np.where(rng.random((1,S))<.5,rng.random((n,S)),rng.integers(0,2,(n,S))); K=np.exp(-L*g)
        w[2]=max(w[2],np.abs(ang(K,h*np.sqrt(K[:-1]))-45).max()-t)
    ok(f"Q={Q:g} no random violation",max(w)<1e-7,f"deviation range monotone -{b:.4f}/+{a:.4f}, any {t:.4f}")
    y=np.linspace(0,2*np.pi,40001)[1:]; K=np.array([1.,1/Q]); d=ang(K,[y/np.sqrt(2)])-45  # two layers attain
    ok(f"Q={Q:g} two layers attain",abs(d.max()-a)<1e-5 and abs(d.min()+b)<1e-5)
    D=np.pi/np.sqrt(2); K=np.array([Q**-(j%2) for j in range(14)]); h=D*np.sqrt(K[:-1])  # periodic, each layer pi/2 Ekman depths
    d=ang(K,[h[0]*y/np.pi if j==0 else h[j] for j in range(13)])-45
    ok(f"Q={Q:g} alternating layers attain",abs(d.max()-t)<1e-5)
# first integral: sign of dJ/dt
W=rng.random(20000)*3+1j*rng.uniform(-1,1,20000); W=W[np.abs(np.angle(W))<np.pi/4]; a,b=rng.uniform(.1,5,(2,W.size))
J=np.real((1+1j)*2*np.sqrt(b)/(W**2-b)*E8*(a-W**2)); F=2*np.sqrt(2*b)*(a-b)*np.imag(W**2)/abs(W**2-b)**2
ok("identity for dJ/dt",np.allclose(J,F,rtol=1e-7,atol=1e-9))
for nm,K,lo,hi in (("exp decrease",lambda z:np.exp(-z)+1e-3,45-c0,90),("exp increase",lambda z:1.01-np.exp(-z),0,45+c0),("linear increase",lambda z:.001+.4*z,0,45+c0),
    ("tanh drop",lambda z:1.001-np.tanh(6*(z-2.7)),45-c0,90),("sharp drop",lambda z:np.where(z<2.7,1,1e-3),45-c0,90)):
    x=fd(K,25.); ok("finite volumes, "+nm,lo-1e-3<x<hi+1e-3,f"{x:.3f}")
def finite(K,h,W): # all layers finite, bottom value W (0: no slip)
    for j in range(len(h)-1,-1,-1):
        r=1/np.sqrt(K[j]); m=(W-r)/(W+r)*np.exp(-2*E8*np.minimum(h[j]*r,50)); W=r*(1+m)/(1-m)
    return 45-np.degrees(np.angle(W))
mx=0
for n in (1,2,4,8):
    g=np.sort(rng.random((n,60000)),0)*rng.uniform(0,9,60000); K=np.exp(g); mx=max(mx,finite(K,np.exp(rng.uniform(-6,1.5,g.shape))*np.sqrt(K),0j).max())
ok("no-slip bottom, K nondecreasing with depth",mx<45+c0+1e-9,f"largest {mx:.5f}")
K=[1,.01];x=fd(lambda z:np.where(z<.3,1,.01),25.); ok("two solvers agree",abs(x-ang(np.array(K),[.3]))<.02,f"{x:.4f}")
for al,Qe in ((10,174.7),(20,20.14),(30,5.108),(75,50.14)):
    l=brentq(lambda l:A(l)-abs(45-al),1e-5,20); Q=(np.tanh((np.pi+l)/2)/np.tanh(l/2))**2
    ok(f"contrast for {al} deg",abs(Q/Qe-1)<1e-3 and abs(A(lany(Q))-abs(45-al))<1e-6,f"{Q:.4g} (two-layer {1/np.tanh(l/2)**2:.4g})")
sys.exit(bool(bad))
