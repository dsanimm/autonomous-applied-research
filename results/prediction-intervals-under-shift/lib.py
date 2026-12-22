import os
for k in ("OMP","OPENBLAS","MKL","NUMEXPR"): os.environ.setdefault(k+"_NUM_THREADS","2")
import numpy as np, re, zipfile
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),"data")
def _csv(p,sep=",",skip=1,cols=None): return np.genfromtxt(os.path.join(D,p),delimiter=sep,skip_header=skip,usecols=cols)
def load(name):
    """returns X, y, group (natural source=0/target=1 or None)"""
    if name=="airfoil":
        a=np.loadtxt(os.path.join(D,"d291/airfoil_self_noise.dat")); X=a[:,:5].copy(); X[:,0]=np.log(X[:,0]); X[:,4]=np.log(X[:,4]); return X,a[:,5],None
    if name=="wine":
        r=_csv("d186/winequality-red.csv",";"); w=_csv("d186/winequality-white.csv",";"); a=np.vstack([r,w])
        return a[:,:11],a[:,11],np.r_[np.zeros(len(r),int),np.ones(len(w),int)]
    if name=="ccpp":
        z=zipfile.ZipFile(os.path.join(D,"d294/CCPP/Folds5x2_pp.xlsx")); s=z.read("xl/worksheets/sheet1.xml").decode()
        rows=[re.findall(r"<v>(.*?)</v>",r) for r in re.findall(r"<row .*?</row>",s,re.S)[1:]]
        a=np.array(rows,float); return a[:,:4],a[:,4],None
    if name=="superconduct":
        a=_csv("d464/train.csv"); return a[:,:81],a[:,81],None
    if name=="bike":
        a=_csv("d275/hour.csv",cols=(2,3,4,5,6,7,8,9,10,11,12,13,16)); X=a[:,[0,2,3,4,5,6,7,8,9,10,11]] # season,(yr dropped),month,hour,holiday,weekday,workingday,weather,temp,atemp,hum,wind
        h=a[:,3]; X=np.c_[X,np.sin(2*np.pi*h/24),np.cos(2*np.pi*h/24)]
        return X,np.log1p(a[:,12]),a[:,1].astype(int)
    if name=="communities":
        raw=[l.strip().split(",") for l in open(os.path.join(D,"d183/communities.data"))]
        st=np.array([int(r[0]) for r in raw]); M=np.array([[np.nan if v=="?" else float(v) for v in r[5:]] for r in raw])
        X=M[:,:-1]; X=X[:,~np.isnan(X).any(0)]; return X,M[:,-1],(st>25).astype(int)
def quad(X,mu,sd,maxd=12):
    Z=np.clip((X-mu)/sd,-10,10)
    if Z.shape[1]<=maxd:
        i,j=np.triu_indices(Z.shape[1]); Z=np.c_[Z,Z[:,i]*Z[:,j]]
    return np.c_[np.ones(len(Z)),Z]
def ridge(X,y,lam=1.0):
    mu,sd=X.mean(0),X.std(0)+1e-9; A=quad(X,mu,sd); P=lam*np.eye(A.shape[1]); P[0,0]=1e-9
    b=np.linalg.solve(A.T@A+P,A.T@y); return lambda Q: quad(Q,mu,sd)@b
def logistic(X,g,lam=1.0,it=30):
    mu,sd=X.mean(0),X.std(0)+1e-9; A=quad(X,mu,sd); b=np.zeros(A.shape[1]); P=lam*np.eye(len(b))
    for _ in range(it):
        p=1/(1+np.exp(-np.clip(A@b,-30,30))); W=p*(1-p)+1e-6
        b=b-np.linalg.solve((A.T*W)@A+P,A.T@(p-g)+lam*b)
    return lambda Q: quad(Q,mu,sd)@b
def floors(w,n):
    """w: density ratio on an equal-mass finite pool (mean 1). Returns V=E[max of n+1]/(n+1), V2=E[2nd max]/(n+1)."""
    w=np.sort(w); m=len(w); F=np.arange(m+1)/m; N=n+1
    return (w*np.diff(F**N)).sum()/N,(w*np.diff(F**N+N*F**(N-1)*(1-F))).sum()/N
def V_roc(w,n):
    """independent route: integral of n(1-s)^(n-1) R(s), R=piecewise linear ROC of w, exact per segment"""
    q=np.sort(w)[::-1]/len(w); m=len(q); R=np.r_[0,np.cumsum(q)]; s=np.arange(m+1)/m
    # antiderivs of n(1-s)^(n-1) and s*n(1-s)^(n-1)
    G=-(1-s)**n; H=-s*(1-s)**n-(1-s)**(n+1)/(n+1)
    sl=q*m; a=R[:-1]-sl*s[:-1]; return (a*np.diff(G)+sl*np.diff(H)).sum()
def miss_max(s,w,n):
    """exact target miss of {score<=max of n source scores} on the pool"""
    S=np.sort(s); return ((w/len(w))*(np.searchsorted(S,s,"right")/len(s))**n).sum(), ((w/len(w))*((np.searchsorted(S,s,"left"))/len(s))**n).sum()
def tilt(z,ess):
    f=lambda b:(lambda v:v/v.mean())(np.exp(b*z-np.max(b*z)))
    lo,hi=0,50.
    for _ in range(80):
        b=(lo+hi)/2
        if 1/np.mean(f(b)**2)>ess: lo=b
        else: hi=b
    return f(lo),lo
def solve_level(w,n,alpha,rng,reps):
    """largest a with E[max(a*sum w, max w)]/(n+1)<=alpha; None if infeasible (V>alpha)"""
    sm,mx=[],[]
    for _ in range(reps//500):
        W=w[rng.integers(0,len(w),(500,n+1))]; sm.append(W.sum(1)); mx.append(W.max(1))
    sm=np.concatenate(sm); mx=np.concatenate(mx)
    f=lambda a:np.maximum(a*sm,mx).mean()/(n+1)*(1/(sm.mean()/(n+1)))
    if floors(w,n)[0]>alpha: return None
    if f(0)>alpha: return 0.
    lo,hi=0,alpha
    for _ in range(50):
        a=(lo+hi)/2; lo,hi=(a,hi) if f(a)<=alpha else (lo,a)
    return lo
def simulate(s,w,n,alpha,a,rng,reps):
    m=len(w); q=np.cumsum(w/m); q/=q[-1]; o=dict(wv=0,wc=0,rc=0,rinf=0); lw=[];lr=[]
    for _ in range(reps//500):
        I=rng.integers(0,m,(500,n)); T=np.minimum(np.searchsorted(q,rng.random(500)),m-1)
        S=s[I]; k=np.argsort(S,1); S=np.take_along_axis(S,k,1); W=np.take_along_axis(w[I],k,1); wt=w[T]; st=s[T]
        tot=W.sum(1)+wt; C=np.cumsum(W,1)/tot[:,None]; pm=np.maximum(W.max(1),wt)/tot
        def thr(lev):
            idx=(C<(1-lev)[:,None]-1e-12).sum(1); t=np.where(idx<n,S[np.arange(500),np.minimum(idx,n-1)],np.inf); return t
        t=thr(np.full(500,alpha)); o["wv"]+=np.isinf(t).sum(); o["wc"]+=(st<=t).sum(); lw.append(t)
        if a is not None:
            r=thr(np.maximum(a,pm)); o["rinf"]+=np.isinf(r).sum(); o["rc"]+=(st<=r).sum(); lr.append(r)
    R=reps//500*500; out={"wcp_infinite":o["wv"]/R,"wcp_cov":o["wc"]/R}
    lw=np.concatenate(lw); out["wcp_medlen"]=float(np.median(lw))
    if a is not None:
        lr=np.concatenate(lr); out.update(re_cov=o["rc"]/R,re_infinite=o["rinf"]/R,re_medlen=float(np.median(lr)),re_meanlen=float(lr.mean()),wcp_meanlen_finite=float(lw[np.isfinite(lw)].mean()))
    return out
def prep(name,seed=0):
    X,y,g=load(name); rng=np.random.default_rng(seed); p=rng.permutation(len(y)); tr,po=p[:len(p)//2],p[len(p)//2:]
    f=ridge(X[tr],y[tr]); s=np.abs(y[po]-f(X[po])); mu,sd=X[tr].mean(0),X[tr].std(0)+1e-9
    _,_,v=np.linalg.svd((X[tr]-mu)/sd,full_matrices=False); v=v[0]*np.sign(v[0][np.argmax(abs(v[0]))])
    return ((X[po]-mu)/sd)@v,s,X[po],y[po]
def cert(gs,gt,n):
    """unbiased estimate of P(target score > all n source scores) from held-out scores; ties count as NOT exceeding"""
    from math import lgamma
    m=len(gs); S=np.sort(gs); below=np.searchsorted(S,gt,"left"); lc=lambda a,b:lgamma(a+1)-lgamma(b+1)-lgamma(a-b+1)
    v=np.array([np.exp(lc(b,n)-lc(m,n)) if b>=n else 0. for b in below]); return v
