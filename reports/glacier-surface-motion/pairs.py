"""Explicit surface pairs (s, s+omega), omega = t*a(x)*cos(kx), on a flat trough floor. Prints prediction and computed pairings."""
import numpy as np,sys,time,json; from fem import *
from first import sm,dsm
def glacier(F,W,H0,H1,L):
    def s(x):
        r=abs(x); return np.where(r<F+W,H0+(H1-H0)*sm((r-F)/W),H1*np.cos(np.pi/2*np.clip((r-F-W)/(L-F-W),0,1)))
    def ds(x):
        r=abs(x); return np.sign(x)*np.where(r<F+W,(H1-H0)*dsm((r-F)/W)/W,-H1*np.pi/2/(L-F-W)*np.sin(np.pi/2*np.clip((r-F-W)/(L-F-W),0,1)))
    return s,ds
CASES={'steep':((300.,900.,300.,600.,3000.),150.),'moderate':((100.,900.,300.,450.,3000.),80.)}
GAM=2*A*RHOG**N/(N+2); ETA0=500.; EPS=0.01
def mesh(geo,half,lam,H0,ref):
    F,W,_,_,L=geo; h=lam/ref; n=int(np.ceil(half/h)); x=[0.];
    x=list(np.linspace(0,half,n+1)); d=half/n
    while x[-1]<L:
        d=min(d*1.3,150.*8/ref); x.append(x[-1]+d)
    x=np.array(x); i=n; x[i:]=half+(x[i:]-half)*(L-half)/(x[-1]-half)
    z=[0.]; d=lam/ref/1.5/H0
    while z[-1]<1: z.append(z[-1]+d); d=min(d*1.35,0.12*8/ref)
    z=1-np.array(z)/z[-1]; return Mesh(np.r_[-x[:0:-1],x],z[::-1])
def run(case,lam,ts,ref,eps=EPS):
    geo,half=CASES[case]; s,ds=glacier(*geo); m=mesh(geo,half,lam,geo[2],ref); k=2*np.pi/lam
    a=lambda x:np.where(abs(x)<half,np.cos(np.pi*x/2/half)**4,0); da=lambda x:np.where(abs(x)<half,-4*np.pi/2/half*np.cos(np.pi*x/2/half)**3*np.sin(np.pi*x/2/half),0)
    om=lambda x:a(x)*np.cos(k*x); dom=lambda x:da(x)*np.cos(k*x)-k*a(x)*np.sin(k*x)
    U=solve(m,s,ds); x,w=quadx(m); u,v,ux=surf(m,U,x)
    et=nu(2*ux**2); r=1-(1-1/N)*2*ux**2/(2*ux**2+MU0)
    pred=[.5*np.sum(w*ux*om(x)**2),np.sum(w*RHOG*om(x)**2/(2*k*np.sqrt(r)*et))]; I2=np.sum(w*om(x)**2)
    out=[]
    for t in ts:
        st=lambda x:s(x)+t*om(x); dst=lambda x:ds(x)+t*dom(x)
        V=solve(m,st,dst,u0=U); P=Phi(m,V,dst,om)-Phi(m,U,ds,om)      # pairing/t
        R=GAM*ETA0**5*np.sum(w*(dst(x)**3-ds(x)**3)*dom(x))
        nrm=t**4*np.sum(w*(om(x)**4+(100e3)**4*dom(x)**4))            # W^{1,4} norm^4 with [L]=100 km
        out.append(dict(case=case,lam=lam,ref=ref,ndof=len(m.free),t=t,ux0=float(np.interp(0,x,ux)),umax=float(abs(U[:2*m.nv]).max()),
          stokes=P*t/(t*t*I2),pred_conv=pred[0]/I2,pred_relax=pred[1]/I2,reg=(1-eps)*P*t+eps*R*t,reg_over_stokes=eps*R/((1-eps)*abs(P)),rho=((1-eps)*P*t+eps*R*t)/nrm/YR))
        q=out[-1]; print(f"{case:9s} lam={lam:5.1f} ref={ref:2d} dof={q['ndof']} t={t:8.2g} umax={q['umax']:.4g} ux0={q['ux0']:.4g} | D/|w|^2={q['stokes']:+.5f} pred={q['pred_conv']+q['pred_relax']:+.5f} ({q['pred_conv']:+.4f},{q['pred_relax']:+.4f}) | regularized pairing={q['reg']:+.3e} eps-term/Stokes={q['reg_over_stokes']:.3g} rho={q['rho']:+.2e}",flush=True)
    return out
