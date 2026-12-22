import os
for k in ("OMP","OPENBLAS","MKL","NUMEXPR"): os.environ[k+"_NUM_THREADS"]="2"
import numpy as np
def nash(U,lam,w=None,tol=1e-12,x0=None):
    """argmax sum_i w_i log(u_i.x)+lam*sum log x_j on the simplex: Newton with backtracking line search."""
    m,d=U.shape; w=np.ones(m) if w is None else w
    U=U/U.max(1,keepdims=True); x=np.full(d,1/d) if x0 is None else x0.copy(); T=w.sum()+lam*d
    F=lambda x:w@np.log(U@x)+lam*np.log(x).sum()
    f=F(x)
    for it in range(1000):
        v=U/(U@x)[:,None]; g=v.T@w+lam/x        # KKT: g_j = T
        s=v*x; H=(s*w[:,None]).T@s+lam*np.eye(d) # scaled Hessian in e=dx/x
        a=np.linalg.solve(H,np.c_[g*x,x]); mu=(x@a[:,0])/(x@a[:,1]); e=a[:,0]-mu*a[:,1]
        dec2=max(e@H@e,0); t=min(1.,.95/max(1e-300,(-e).max()))
        while dec2>1e-10:
            y=x*(1+t*e); y/=y.sum()
            if F(y)>=f+.1*t*dec2 or t<1e-12: break
            t/=2
        x=x*(1+t*e); x/=x.sum(); f=F(x)
        if dec2<tol**2: break
    return x
if __name__=='__main__':
    rng=np.random.default_rng(0);w1=w2=w3=w4=0;res=0
    for t in range(1500):
        d=int(rng.integers(2,7));N=int(rng.integers(1,40));lam=float(rng.choice([1,1.5,d+2,np.sqrt(N/(d-1))]));
        if lam<1: lam=1.
        k=rng.integers(4)
        U=[np.exp(rng.normal(size=(N,d))*rng.choice([.3,2,6])),(rng.random((N,d))<.4)*1.+0,np.eye(d)[rng.integers(0,d,N)],rng.random((N,d))**8][k]
        U[U.sum(1)==0]=1
        x=nash(U,lam);v=U/(U@x)[:,None];T=N+lam*d;res=max(res,abs(v.sum(0)+lam/x-T).max()/T)
        r=np.zeros(N)
        for i in range(N):
            z=nash(np.delete(U,i,0),lam,x0=x) if N>1 else np.full(d,1/d)
            r[i]=(U[i]@x)/(U[i]@z);rho=x/z
            w1=max(w1,(rho.max()-1)*lam,(1/rho.min()-1)*lam)
        s=v*x;H=s.T@s+lam*np.eye(d);Hi=np.linalg.inv(H);P=Hi-np.outer(Hi@x,Hi@x)/(x@Hi@x)
        h=np.einsum('ij,jk,ik->i',s,P,s)
        w2=max(w2,((r-1)/((1+1/lam)**3*h+1e-300))[h>1e-9].max() if (h>1e-9).any() else 0);w3=max(w3,h.sum()/(d-1))
        tot=(v*r[:,None]).sum(0)
        w4=max(w4,(tot/((1+1/lam)*(N+lam*(d-1)))).max())
        if lam==d+2: w4=max(w4,(tot/(N+d*(d+2))).max())
    print('KKT residual',res);print('max lam*(ratio-1) <=1:',w1,'\n(r-1)/((1+1/lam)^3 h) <=1:',w2,'\nsum h/(d-1) <=1:',w3,'\nLOO total/bound <=1:',w4)
