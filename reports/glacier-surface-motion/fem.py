"""2D (one map dimension) Glen-Stokes, Q2-Q1 on (x,zeta) with the exact map z = zeta*s(x), flat bed b=0.
Units: m, yr, bar.  A = 0.1 bar^-3 yr^-1 (=3.1689e-24 Pa^-3 s^-1), rho g = 910*9.81 Pa/m, mu0 = 1e-19 s^-2."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
YR=3.1556926e7; A=3.1689e-24*1e15*YR; RHOG=910*9.81/1e5; MU0=1e-19*YR**2; N=3
def nu(d2,n=N):               # nu(D) = nu_p (|D|^2+mu0)^((p-2)/2), full viscous stress 2 nu D
    return 0.5*A**(-1/n)*(0.5*(d2+MU0))**((1/n-1)/2)
gp,gw=np.polynomial.legendre.leggauss(4); gp=(gp+1)/2; gw=gw/2
q2=lambda t:np.array([(1-t)*(1-2*t),4*t*(1-t),t*(2*t-1)]); dq2=lambda t:np.array([4*t-3,4-8*t,4*t-1])
q1=lambda t:np.array([1-t,t])
class Mesh:
    def __init__(m,X,Z):      # element edges in x and zeta
        m.X,m.Z=X,Z; m.nx,m.nz=len(X)-1,len(Z)-1
        m.x2=np.sort(np.r_[X,(X[1:]+X[:-1])/2]); m.n2x,m.n2z=2*m.nx+1,2*m.nz+1
        m.nv=m.n2x*m.n2z; m.np=(m.nx+1)*(m.nz+1); m.nd=2*m.nv+m.np
        I,J=np.meshgrid(np.arange(m.nx),np.arange(m.nz),indexing='ij'); I=I.ravel();J=J.ravel(); m.I,m.J=I,J
        m.vd=np.stack([(2*I+a)*m.n2z+2*J+b for a in range(3) for b in range(3)],1)
        m.pd=np.stack([(I+a)*(m.nz+1)+J+b for a in range(2) for b in range(2)],1)
        fix=np.zeros((m.n2x,m.n2z),bool); fix[:,0]=True; fix[0]=True; fix[-1]=True; f=fix.ravel()
        m.free=np.flatnonzero(~np.r_[f,f,np.zeros(m.np,bool)])
def solve(m,s,ds,u0=None,n=N,tol=1e-12,verbose=False):
    hx=np.diff(m.X)[m.I]; hz=np.diff(m.Z)[m.J]; ld=np.hstack([m.vd,m.vd+m.nv,m.pd+2*m.nv]); ne=len(m.I)
    U=np.zeros(m.nd) if u0 is None else u0.copy(); Q=[]
    for a in range(4):
        for b in range(4):
            x=m.X[m.I]+gp[a]*hx; ze=m.Z[m.J]+gp[b]*hz; S=s(x); dS=ds(x)
            fx=np.outer(dq2(gp[a]),q2(gp[b])).ravel()/hx[:,None]; fz=np.outer(q2(gp[a]),dq2(gp[b])).ravel()/hz[:,None]
            Nz=fz/S[:,None]; Nx=fx-(ze*dS/S)[:,None]*fz
            Q.append((Nx,Nz,np.outer(q2(gp[a]),q2(gp[b])).ravel(),np.outer(q1(gp[a]),q1(gp[b])).ravel(),gw[a]*gw[b]*hx*hz*S))
    r0=None; res=[]
    for it in range(60):
        K=np.zeros((ne,22,22)); R=np.zeros((ne,22)); uu=U[m.vd]; ww=U[m.vd+m.nv]; pp=U[m.pd+2*m.nv]
        pic=(u0 is None and it<8)
        for Nx,Nz,Nq,Pq,w in Q:
            ux=(Nx*uu).sum(1);uz=(Nz*uu).sum(1);wx=(Nx*ww).sum(1);wz=(Nz*ww).sum(1);p=pp@Pq
            e12=(uz+wx)/2; d2=ux**2+wz**2+2*e12**2; v=nu(d2,n) if (it or u0 is not None) else nu(0*d2+1e-2,n)
            B=np.zeros((ne,3,18)); B[:,0,:9]=Nx; B[:,1,9:]=Nz; B[:,2,:9]=Nz/2; B[:,2,9:]=Nx/2
            W=np.array([1,1,2.]); D=np.stack([ux,wz,e12],1)
            BD=np.einsum('eij,ei->ej',B,D*W)
            K[:,:18,:18]+=np.einsum('e,eij,i,eik->ejk',2*v*w,B,W,B,optimize=True)
            if not pic: K[:,:18,:18]+=np.einsum('e,ej,ek->ejk',2*v*w*(1/n-1)/(d2+MU0),BD,BD,optimize=True)
            div=np.hstack([Nx,Nz]); G=-w[:,None,None]*div[:,:,None]*Pq[None,None,:]
            K[:,:18,18:]+=G; K[:,18:,:18]+=G.transpose(0,2,1)
            R[:,:18]+=(2*v*w)[:,None]*BD-(w*p)[:,None]*div; R[:,9:18]+=RHOG*w[:,None]*Nq
            R[:,18:]-=(w*(ux+wz))[:,None]*Pq
        r=np.bincount(ld.ravel(),R.ravel(),m.nd)[m.free]
        M=sp.csc_matrix((K.ravel(),(np.repeat(ld,22,1).ravel(),np.tile(ld,(1,22)).ravel())),(m.nd,m.nd))[m.free][:,m.free]; del K
        sc=1/np.sqrt(np.maximum(abs(M).max(0).toarray().ravel(),1e-300)); Ms=sp.diags(sc)@M@sp.diags(sc)
        lu=sla.splu(Ms.tocsc(),permc_spec='COLAMD',diag_pivot_thresh=0.1)
        d=lu.solve(-r*sc); d+=lu.solve(-r*sc-Ms@d); d*=sc; del lu
        U[m.free]+=d; un=abs(U[:2*m.nv]).max(); du=abs(np.r_[np.zeros(0),d[:np.searchsorted(m.free,2*m.nv)]]).max()/un
        if verbose: print(it,f'{du:.2e} umax={un:.4g} m/yr',flush=True)
        if du<tol and not pic: break
    return U
def surf(m,U,x):              # u,w,u_x on the surface as function of x (u_x along the surface = horizontal derivative of trace)
    i=np.clip(np.searchsorted(m.X,x,side='right')-1,0,m.nx-1); h=np.diff(m.X)[i]; t=(x-m.X[i])/h; f=q2(t); g=dq2(t)/h
    k=[(2*i+a)*m.n2z+m.n2z-1 for a in range(3)]
    return sum(f[a]*U[k[a]] for a in range(3)),sum(f[a]*U[k[a]+m.nv] for a in range(3)),sum(g[a]*U[k[a]] for a in range(3))
def quadx(m):
    h=np.diff(m.X); g,w=np.polynomial.legendre.leggauss(6); return (m.X[:-1,None]+h[:,None]*(g+1)/2).ravel(),(h[:,None]*w/2).ravel()
def Phi(m,U,ds,om):           # Phi(s)[omega] = -int (w - u s') omega dx
    x,w=quadx(m); u,v,_=surf(m,U,x); return -np.sum(w*(v-u*ds(x))*om(x))
