# Independent check. Usage: python -B referee_check.py R|I|L|B|T|G|C|D|Q1|Q2
# R slope constants, I inequality (6), L Theorem 1 on lines, B beta=0.2, T Table 2 (written before reading verify.py);
# G node/grid test, C and D Table 3 recomputed (use the circle family in slope_runs/mc.py), Q the paper's code with 16 (Q1) or 64 (Q2) nodes
import sys, numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr
from scipy.linalg import cholesky
phi=lambda x: np.exp(-x*x/2)/np.sqrt(2*np.pi)
def arc(a,b,sag,n):
    """points on circular arc from exit a=(x,y) to entry b, bulging below the chord by sag"""
    a=np.asarray(a,float);b=np.asarray(b,float);c=b-a;l=np.hypot(*c);Rr=(l*l/4+sag*sag)/(2*sag)
    nrm=np.array([-c[1],c[0]])/l              # up-left normal
    O=(a+b)/2+nrm*(Rr-sag); 
    half=2*np.arctan2(2*sag,l); mid=-nrm; t=np.linspace(-half,half,n)
    # rotate mid by t (counter-clockwise goes from exit to entry)
    P=O+Rr*np.stack([mid[0]*np.cos(t)-mid[1]*np.sin(t), mid[0]*np.sin(t)+mid[1]*np.cos(t)],-1)
    return O,Rr,2*half*Rr,P
def stab(be,a,b,sag,n=1201):
    """stability number of the circle: driving moment/(radius*arc length), gamma=H=1"""
    O,Rr,Ln,P=arc(a,b,sag,n)
    cot=1/np.tan(be); top=[[cot,1.]] 
    if a[0]<0: top=[[cot,1.],[0.,0.]]
    poly=np.vstack([P,top]); x=poly[:,0]-O[0]; y=poly[:,1]
    x2=np.roll(x,-1);y2=np.roll(y,-1);cr=x*y2-x2*y
    return ((x+x2)*cr).sum()/6/(Rr*Ln),Ln,P,O,Rr
def exitpt(be,q):   # q>0 up the face, q<0 in front of toe
    return (q*np.cos(be),q*np.sin(be)) if q>0 else (q,0.)
def toe(be,p,q=0.,n=1201):
    return stab(be,exitpt(be,q),(1/np.tan(be)+p[0],1.),p[1],n)
def deep(be,p,D=1.,n=1201):  # centre (p0,p1), tangent to y=-D
    xc,yc=p;Rr=yc+D;a=(xc-np.sqrt(Rr**2-yc**2),0.);b=(xc+np.sqrt(Rr**2-(1-yc)**2),1.)
    l=np.hypot(b[0]-a[0],b[1]-a[1]);d=np.sqrt(Rr**2-l*l/4)
    cm=((a[0]+b[0])/2,(a[1]+b[1])/2);
    sag=Rr-d if (yc-cm[1])>0 else Rr+d
    return stab(be,a,b,sag,n)
def cen(P,L,ratio):
    w=np.ones(len(P));w[[0,-1]]=.5;w/=w.sum();S=P/np.array([ratio,1.]);m=w@S;return m,(w@(S-m)**2).sum()
def Rconst(f,p,ratios):
    h=2e-3;k=len(p);E=np.eye(k)*h
    lnF=lambda p:-np.log(f(p)[0]);H=np.zeros((k,k))
    for i in range(k):
        for j in range(k):
            H[i,j]=(lnF(p+E[i]+E[j])-lnF(p+E[i]-E[j])-lnF(p-E[i]+E[j])+lnF(p-E[i]-E[j]))/(4*h*h)
    out=[]
    for r in ratios:
        m,g2=cen(f(p)[2],1,r)
        J=np.stack([(cen(f(p+e)[2],1,r)[0]-cen(f(p-e)[2],1,r)[0])/(2*h) for e in E],1)
        out.append(np.trace(J@np.linalg.inv(H)@J.T)/g2)
    return out,g2,H
def crit(f,starts):
    best=None
    for s in starts:
        try:r=minimize(lambda p:-f(p)[0] if np.all(np.isfinite(f(p)[0])) else 1,s,method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-12,maxiter=2000))
        except Exception:continue
        if best is None or r.fun<best.fun:best=r
    return best.x
if 'R' in sys.argv[1]:
  for d in (90,75,60,53,50,45,26.565,18.435):
    be=np.radians(d)
    f=lambda p:toe(be,p) if p[1]>1e-3 and p[0]>-1/np.tan(be) else (-1,)
    p=crit(f,[(.5,.2),(1,.5),(1.5,1.)])
    s=toe(be,p);R,_,_=Rconst(f,p,(1,5,20))
    kink=[]
    for q in (.01,-.01):
        g=lambda u:toe(be,u,q) if u[1]>1e-3 else (-1,)
        kink.append((-np.log(toe(be,crit(g,[p]),q)[0])+np.log(s[0]))/.01)
    fd=lambda p:deep(be,p) if p[1]>0.05 and abs(1-p[1])<p[1]+1 else (-1,)
    pd=crit(fd,[(.3,1.5),(1/np.tan(be)/2,2.),(.5,1.2)]);sd=deep(be,pd);Rd,_,_=Rconst(fd,pd,(1,))
    m1=cen(s[2],1,1);m2=cen(sd[2],1,1)
    print(d,'toe N %.4f R'%s[0],np.round(R,3),'lowest y %.3f'%s[2][:,1].min(),'kink slopes up/front',np.round(kink,3),'| deep N %.4f R %.3f'%(sd[0],Rd[0]),'F2/F1 %.3f cdist %.3f g2 %.3f'%(s[0]/sd[0],np.hypot(*(m1[0]-m2[0])),m1[1]),flush=True)
if 'I' in sys.argv[1]:
  from scipy.special import erf,erfi
  v=lambda t:np.sqrt(np.pi)*erf(t)/t-(1-np.exp(-t*t))/t**2
  x,w=np.polynomial.legendre.leggauss(60)
  def h(v):
    b=1-np.sqrt(v);u=(x+1)/2*b[:,None];return b/2*(np.exp((u-u*u/2)/v[:,None])@w)
  t=np.geomspace(.75,12,40001);r=h(v(t[:-1]))/(v(t[:-1])*t[1:]**2/12);print('iii min ratio',r.min(),'at',t[r.argmin()])
  t=np.geomspace(.01,40,4001);r=h(v(t))/(v(t)*t**2/12);print('pointwise min ratio',r.min(),t[r.argmin()])
if 'L' in sys.argv[1]:
  rng=np.random.default_rng(5)
  gu,gw=np.polynomial.legendre.leggauss(6);gu=(gu+1)/2;gw=gw/2
  for b0,kap,sig in ((.5,4.,0),(.5,4.,.6),(1.5,10.,.4),(.2,30.,.8)):
    for th in (6.,12.):
      xs=np.linspace(-1,1,61)*min(1.5,8*np.sqrt(2)/th/kap)  # grid scaled to the minimiser, else the grid loses kappa h^2/24
      e=1/th**2
      A=np.exp(-(gu[:,None]-gu)**2/th**2);B=np.exp(-(xs[:,None]-xs)**2/th**2)
      def rt(M):
        l,U=np.linalg.eigh(M);return U*np.sqrt(np.clip(l,0,None))
      a_,b_=rt(A),rt(B);N=40000;i0=30
      Z=np.einsum('xj,njk,uk->nxu',b_,rng.standard_normal((N,61,6))[:,:,:],a_,optimize=True)
      V0=gw@A@gw;Y0=Z[:,i0]@gw;beta=np.outer(B[:,i0],A@gw)/V0
      Zp=Z-Y0[:,None,None]*beta
      lo=np.full(N,-8.);hi=np.full(N,8.);d=b0+kap*xs**2/2
      for _ in range(34):
        m=(lo+hi)/2;z=Zp+m[:,None,None]*beta
        M=d+(z@gw if sig==0 else np.log(np.exp(sig*z)@gw)/sig)
        f=M.min(1)<=0;lo=np.where(f,m,lo);hi=np.where(f,hi,m)
      q=ndtr(lo/np.sqrt(V0));c=(q-ndtr(-b0))/(e*phi(b0))
      print(f'lines b0={b0} kappa={kap} sigma={sig} theta={th}: coefficient {c.mean():.4f} +- {c.std()/N**.5:.4f}; formula {1/kap-(b0+sig)/12:.4f}',flush=True)

def family(be,D,npt=61,gauss=False):
    cot=1/np.tan(be);W=[];L=[]
    ground=lambda x:np.clip(x*np.tan(be),0,1)
    def add(a,b,sag):
        with np.errstate(all='ignore'): r=stab(be,a,b,sag,npt)
        P=r[2]
        if np.any(P[1:-1,1]>ground(P[1:-1,0])+1e-9) or P[:,1].min()<-D-1e-6 or 2*sag>np.hypot(b[0]-a[0],b[1]-a[1]) or r[0]<=0: return
        L.append(r[0]);W.append(P)
    for q in [.7,.5,.3,.15,0]+[-.1,-.25,-.4,-.6,-.8,-1,-1.25,-1.5,-2]:
        if q>0 and q*np.sin(be)>.9: continue
        a=exitpt(be,q)
        for p in np.r_[.1,.2,.3:2.01:.1,2.25,2.5,3]:
            b=(cot+p,1.);l=np.hypot(b[0]-a[0],b[1]-a[1]);lo,hi=1e-3,l/2
            if arc(a,b,hi,201)[3][:,1].min()<-D:
                for _ in range(40):
                    m=(lo+hi)/2
                    if arc(a,b,m,401)[3][:,1].min()<-D: hi=m
                    else: lo=m
            else: lo=hi
            for f in (.15,.3,.45,.6,.75,.88,1.): add(a,b,lo*f)
    f=lambda p:toe(be,p) if p[1]>1e-3 and p[0]>-cot else (-1,)
    p=crit(f,[(.5,.2),(1,.5),(1.5,1.)]); i0=len(L); add((0.,0.),(cot+p[0],1.),p[1])
    if D>0:
        fd=lambda p:deep(be,p) if p[1]>0.05 else (-1,)
        pd=crit(fd,[(.3,1.5),(cot/2,2.),(.5,1.2)]);r=deep(be,pd,n=npt);L.append(r[0]);W.append(r[2])
    L=np.array(L);W=np.array(W);wq=np.ones(npt);wq[[0,-1]]=.5
    if gauss:   # 16 Gauss nodes per circle, as in slope_runs/mc.py; nodes picked from the fine arc
        gx,gw=np.polynomial.legendre.leggauss(16);W=W[:,np.rint((gx+1)/2*(npt-1)).astype(int)];wq=gw
    k=L>L.max()/2.6;return W[k],L[k],wq/wq.sum()
def theirs(be,D,npt):   # the paper's own circle family, integrated with npt nodes instead of 16
    sys.path.insert(0,'slope_runs');sys.dont_write_bytecode=True
    import mc;P,N,f=mc.family(np.degrees(be),D+1)
    r=[stab(be,(e,y),(xb,1.),k*np.hypot(xb-e,1-y),npt) for e,y,xb,k in P]
    L=np.array([q[0] for q in r]);W=np.array([q[2] for q in r]);k=L>L.max()/2.6;w=np.ones(npt);w[[0,-1]]=.5
    return W[k],L[k],w/w.sum()
def interp(P,h,w):
    x0=P[...,0].min()-h;y0=P[...,1].min()-h*.999;nx=int((P[...,0].max()-x0)/h)+2;ny=int((P[...,1].max()-y0)/h)+2
    W=np.zeros((len(P),nx*ny),np.float32)
    fx=(P[...,0]-x0)/h;fy=(P[...,1]-y0)/h;i=fx.astype(int);j=fy.astype(int);fx=fx-i;fy=fy-j;r=np.arange(len(P))[:,None]
    for di,wx in((0,1-fx),(1,fx)):
        for dj,wy in((0,1-fy),(1,fy)): np.add.at(W,(r,(i+di)*ny+j+dj),(wx*wy*w).astype(np.float32))
    return W,x0+h*np.arange(nx),y0+h*np.arange(ny)
def table(d,D,kind,ths,FV,N,h,seed=1,npt=61,gauss=False,fam=family):
    be=np.radians(d);P,S,wq=fam(be,D,npt) if fam is theirs else family(be,D,npt,gauss);W,gx,gy=interp(P,h,wq);rel=S.max()/S;c=int(S.argmax());rng=np.random.default_rng(seed)
    print(f'--- h={h} nodes {P.shape[1]} {d} deg, clay {D}H below toe, {kind}, {len(S)} circles, grid {W.shape[1]}, fields {N}, N_crit {S.max():.4f}',flush=True)
    G=np.stack(np.meshgrid(gx,gy,indexing='ij'),-1).reshape(-1,2)
    if kind!='smooth': k=W.any(0);W=W[:,k];G=G[k]
    for th in ths:
        if kind=='smooth':
            def rt(g):
                l,U=np.linalg.eigh(np.exp(-(g[:,None]-g)**2/th**2));return U*np.sqrt(np.clip(l,0,None))
            A,B=rt(gx),rt(gy);Z=np.einsum('ai,nij,bj->nab',A,rng.standard_normal((N,len(gx),len(gy))),B,optimize=True).reshape(N,-1)
            rho=lambda g:np.exp(-((G-g)**2).sum(1)/th**2)
        else:
            rho=lambda g:np.exp(-2*np.sqrt(((G-g)**2).sum(1))/th)
            n=len(G);C=np.empty((n,n),np.float32,order='F')
            for k in range(n): C[:,k]=rho(G[k])
            C[np.diag_indices(n)]+=2e-5;Lc=cholesky(C,lower=True,overwrite_a=True,check_finite=False);Z=np.empty((N,n),np.float32)
            for s in range(0,N,500): Z[s:s+500]=rng.standard_normal((min(500,N-s),n),np.float32)@Lc.T
            del C,Lc
        w=W[c].astype(float);cv=sum(w[k]*rho(G[k]) for k in np.nonzero(w)[0]);V0=w@cv;bt=(cv/V0).astype(np.float32)
        Z=Z.astype(np.float32);Y=Z@W[c];Z-=Y[:,None]*bt
        out=[]
        for V,F in FV:
            sg=np.sqrt(np.log(1+V*V));lim=-np.log(F*rel)+sg*sg/2;b0=np.log(F)/sg-sg/2
            lo=np.full(N,-6.,np.float32);hi=np.full(N,6.,np.float32)
            for _ in range(13):
                m=(lo+hi)/2;f=np.zeros(N,bool)
                for s in range(0,N,1000):
                    f[s:s+1000]=((np.exp(sg*(Z[s:s+1000]+m[s:s+1000,None]*bt))@W.T)<=np.exp(lim).astype(np.float32)).any(1)
                lo=np.where(f,m,lo);hi=np.where(f,hi,m)
            q=ndtr((lo+hi)/2/np.sqrt(V0))/ndtr(-b0);out.append('V%.2f F%.2f: %.3f(%.3f)'%(V,F,q.mean(),q.std()/N**.5))
        print('theta',th,' '.join(out),flush=True)
if 'T' in sys.argv[1]:
  FV=[(v,f) for v in (.3,.5) for f in (1.1,1.3,1.5)]
  table(60,0,'smooth',(.5,1,2,4),FV,3000,.1)
  table(60,1,'smooth',(.5,1,2,4),FV,3000,.1)
if 'G' in sys.argv[1]:   # exponential correlation: effect of quadrature nodes and grid
  for h,npt,g in ((.1,201,True),(.1,61,False),(.07,121,False),(.05,121,False)):
    table(60,1,'exp',(2,4),[(.5,1.5)],3000,h,npt=npt,gauss=g)
if 'C' in sys.argv[1]:   # Table 3 and the 14% figure with the integration refined
  for h in (.07,.05):
    table(60,1,'exp',(2,4),[(.5,1.5)],3000,h,npt=121,fam=theirs)
  for d,F,V in ((45,1.47,(.36,.42,.48,.54,.6)),(26.565,1.47,(.58,.63,.68,.73)),(18.435,1.47,(.68,.73,.78,.83)),(26.565,1.25,(.36,.4,.44,.48,.52)),(26.565,1.7,(.74,.79,.84,.89))):
    table(d,1,'exp',(1,2,4),[(v,F) for v in V],1500,.06,npt=121,fam=theirs)
if 'D' in sys.argv[1]:   # higher V where part C did not reach the crossing; then a convergence test of nodes and grid
  for d,F,V,th in ((26.565,1.47,(.72,.76,.8),(1,)),(18.435,1.47,(.84,.88,.92,.96),(1,2,4)),(26.565,1.7,(.94,.98,1.02,1.06),(1,))):
    table(d,1,'exp',th,[(v,F) for v in V],1500,.06,npt=121,fam=theirs)
  for h,npt in ((.1,121),(.07,121),(.06,241),(.05,121)):
    table(26.565,1,'exp',(1,),[(v,1.47) for v in (.7,.75,.8)],1500,h,npt=npt,fam=theirs)
if 'B' in sys.argv[1]:   # beta=0.2 counterexample, kappa=61.2, theta=0.04, L=1, Gaussian
  th=.04;rng=np.random.default_rng(3);u=(np.arange(100)+.5)/100;xs=np.linspace(-.2,.2,81)
  v=np.exp(-(u[:,None]-u)**2/th**2).mean();l,U=np.linalg.eigh(np.exp(-(xs[:,None]-xs)**2/th**2));Y=np.sqrt(v)*rng.standard_normal((200000,81))@(U*np.sqrt(np.clip(l,0,None))).T
  print('beta=.2 ratio',((.2+61.2*xs**2/2+Y).min(1)<=0).mean()/ndtr(-.2))
if 'Q' in sys.argv[1]:   # the paper's own simulation code with only the number of nodes per circle (16) and the grid step changed
  import time;sys.path.insert(0,'slope_runs');sys.dont_write_bytecode=True
  src=open('slope_runs/mc.py').read().split("if __name__")[0];t0=time.time()
  def load(n):
    ns={};exec(src.replace('leggauss(16)',f'leggauss({n})').replace('np.arange(len(P)),16)',f'np.arange(len(P)),{n})'),ns);return ns
  # variance of the average of exp(-2|h|/theta) along a straight path of length 4.5, theta=1: exact and with n nodes
  a=9.;print('exact variance',2*(a-1+np.exp(-a))/a**2)
  for n in (16,32,64,128):
    x,w=np.polynomial.legendre.leggauss(n);x=(x+1)*2.25;w=w/2;print(n,'nodes',w@np.exp(-2*abs(x[:,None]-x))@w)
  def vc(ns,d,F,th,n,h):
    Vs=np.round(np.arange(.3,1.11,.1),2);o,*_=ns['sim'](d,2,th,'exp',Vs,n,seed=int(10*th),h=h)
    r=[(x<1/F).mean()-ns['pinf'](F,V) for x,V in zip(o,Vs)]
    for m in range(len(r)-1):
      if r[m]<0<=r[m+1]: return Vs[m]+.1*(-r[m])/(r[m+1]-r[m])
    return np.nan
  for nq,h,n in ((16,.1,8000),) if 'Q1' in sys.argv[1] else ((64,.1,2000),):
    ns=load(nq);print('nodes',nq,'grid',h,'fields',n)
    for d,F in ((45,1.47),(26.565,1.47),(18.435,1.47),(26.565,1.25),(26.565,1.7)):
      print('  Vcrit',d,F,[round(float(vc(ns,d,F,th,n,h)),3) for th in (1,2,4)],round(time.time()-t0),flush=True)
