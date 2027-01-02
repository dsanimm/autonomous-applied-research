import sys,time
from geo import *
from scipy import sparse
def family(deg,D,ne=14,nb=16,nk=14,smax=2.6):
    f=max(1/np.tan(np.radians(deg)),1e-12);d=D-1.
    ex=list(-np.linspace(0,1,ne+1)[1:]**1.3*2.6) if d>0 else []
    E=[(x,0.) for x in ex]+[(0.,0.)]+[(f*y,y) for y in(.1,.2,.35,.5)]
    P=[]
    for (e,y) in E:
        for s in np.linspace(.08,1,nb)**1.5*smax:
            xb=f+s
            for k in np.geomspace(.03,.48,nk):P.append((e,y,xb,k))
        # base-tangent versions
    P=np.array(P)
    # tangent circles: for each (e,xb) pick k with low = -d
    if d>0:
        T=[]
        for x in ex:
            for s in np.linspace(.08,1,nb)**1.5*smax:
                ks=np.linspace(.02,.5,400);lo,b=depth(np.full(400,x),0.,np.full(400,f+s),ks);i=np.argmax(lo<=-d)
                if lo[i]<=-d and i>0:T.append((x,0.,f+s,ks[i-1]))
        P=np.r_[P,np.array(T)]
    # refined near toe optimum
    fun=lambda p:float(np.nan_to_num(np.log(NF(0.,0.,p[0],p[1],f)),nan=9.)) if p[1]>.01 and p[0]>f else 9.
    b=minimize(fun,(f+.5,.18),method='Nelder-Mead',options=dict(xatol=1e-8,fatol=1e-12)).x
    Q=[(0.,0.,b[0]+u,b[1]*v) for u in np.linspace(-.4,.6,11) for v in np.geomspace(.5,1.8,11) if b[0]+u>f+.02];P=np.r_[P,np.array(Q)]
    lo,cy=depth(*P.T);N=NF(*P.T,f);x,y=pts(*P.T)
    surf=np.clip(x/f,0,1)
    ok=(lo>=-d-1e-9)&(cy>=1)&np.isfinite(N)&((y<=surf+1e-9).all(1))
    P=P[ok];N=N[ok];return P,N,f
def sim(deg,D,theta,kind,Vs,n=20000,seed=0,h=.1,cap=2.6,toe_only=False,ret=False):
    P,N,f=family(deg,D)
    if toe_only:
        q=(P[:,0]==0)&(P[:,1]==0);P,N=P[q],N[q]
    q=N<cap*N.min();P,N=P[q],N[q]                     # paths with F more than cap times the minimum are dropped
    q16,w16=np.polynomial.legendre.leggauss(16);q16=(q16+1)/2;w16=w16/2
    x,y=pts(*P.T,q=q16);h=min(h,theta/4)
    x0=x.min()-1e-6;y0=y.min()-1e-6;nx=int(np.ceil((x.max()-x0)/h))+1;ny=int(np.ceil((y.max()-y0)/h))+1
    i=((x-x0)/h).astype(int);j=((y-y0)/h).astype(int);a=(x-x0)/h-i;b=(y-y0)/h-j
    idx=lambda i,j:(i*ny+j).ravel();row=np.arange(x.size)
    A=sparse.csr_matrix((np.r_[((1-a)*(1-b)).ravel(),(a*(1-b)).ravel(),((1-a)*b).ravel(),(a*b).ravel()],(np.r_[row,row,row,row],np.r_[idx(i,j),idx(i+1,j),idx(i,j+1),idx(i+1,j+1)])),shape=(x.size,nx*ny))
    used=np.unique(A.indices);A=A[:,used];gx=x0+h*(used//ny);gy=y0+h*(used%ny)
    r2=(gx[:,None]-gx)**2+(gy[:,None]-gy)**2
    C=np.exp(-r2/theta**2) if kind=='sq' else np.exp(-2*np.sqrt(r2)/theta)
    if kind=='sq':
        lam,Q=np.linalg.eigh(C);k=lam>1e-9*lam[-1];L=(Q[:,k]*np.sqrt(lam[k])).astype(np.float32);del Q
    else: L=np.linalg.cholesky(C+1e-9*np.eye(len(C))).astype(np.float32)
    del C,r2
    rng=np.random.default_rng(seed);W=sparse.csr_matrix((np.tile(w16,len(P)),(np.repeat(np.arange(len(P)),16),np.arange(x.size))))
    A=A.astype(np.float32);W=W.astype(np.float32);ratio=(N/N.min()).astype(np.float32);out=[[] for _ in Vs]
    for _ in range(n//250):
        z=rng.standard_normal((L.shape[1],125),dtype=np.float32);Z=A@(L@np.c_[z,-z])
        for m,V in enumerate(Vs):
            s=np.sqrt(np.log(1+V*V));out[m].append(((W@np.exp(s*Z-s*s/2))*ratio[:,None]).min(0))   # strength factor relative to mean
    return [np.concatenate(o) for o in out],len(P),len(used),P[N.argmin()],1/N.min()
from scipy.stats import norm
def pinf(F,V):s=np.sqrt(np.log(1+V*V));return norm.cdf(-(np.log(F)/s-s/2))
if __name__=='__main__':
    t=time.time()
    for deg,D in((60,1),(60,2)):
        o,np_,nn,p,inv=sim(deg,D,1.,'sq',(.3,.5),4000);print(deg,D,np_,nn,p,round(inv,4),time.time()-t)
        for F in(1.1,1.3,1.5,2):print(F,[(round(float((a<1/F).mean()/pinf(F,V)),3)) for a,V in zip(o,(.3,.5))])
