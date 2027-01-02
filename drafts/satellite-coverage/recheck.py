"""Independent checks for README.md, using no code from verify.py. Coverage is decided from the crossing
points of the edges of the satellites' visibility caps. Checks: radii quoted for n=1-4, 8, 9 (estimates from sampled
times at selected inclinations, not certified minima), the inclination limit, and the polynomial root count behind it."""
import os,sys
for k in('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
bad=[]
def ck(n,c,v=''):
    print('ok  ' if c else 'FAIL',n,v,flush=True); c or bad.append(n)
def sats(n,inc,t):
    N=2*n+3;k=np.arange(N);O=2*np.pi*k/N;u=t+2*np.pi*n*k/N
    P=np.stack([np.cos(O),np.sin(O),0*O],1);Q=np.stack([-np.sin(O)*np.cos(inc),np.cos(O)*np.cos(inc),np.sin(inc)+0*O],1)
    return np.cos(u)[:,None]*P+np.sin(u)[:,None]*Q
def worst(X,d):
    """least number of satellites with x.p>d over all p near cap-edge crossings (the two crossing caps not counted)"""
    i,j=np.triu_indices(len(X),1);g=(X[i]*X[j]).sum(1);k=d*d<(1+g)/2;
    if not k.any():return 0
    i,j,g=i[k],j[k],g[k]
    m=d/(1+g)[:,None]*(X[i]+X[j]);w=np.cross(X[i],X[j]);h=np.sqrt(np.maximum(1-(m*m).sum(1),0))/np.linalg.norm(w,axis=1);r=np.arange(len(i));b=99
    for s in(1,-1):
        V=(m+s*h[:,None]*w)@X.T;V[r,i]=V[r,j]=-9;b=min(b,(V>d+1e-12).sum(1).min())
    return b
def radius(n,deg,nt,off):
    """least radius (Earth radii) giving n-fold coverage at the sampled times; inf if none below 5000"""
    N=2*n+3;d=3/N   # cap-area bound: no larger d can work
    for t in np.linspace(0,2*np.pi/N,nt,endpoint=False)+off:
        X=sats(n,np.radians(deg),t)
        if worst(X,d)>=n:continue
        lo,hi=2e-4,d
        if worst(X,lo)<n:return np.inf
        for _ in range(28):
            m=(lo+hi)/2;lo,hi=(m,hi) if worst(X,m)>=n else (lo,m)
        d=lo
    return 1/d
for n,inc,r in((1,43.5,2.81),(2,62,4.14),(3,59,8.28),(4,68,12.28),(8,70,59.36),(9,68.5,81.85)):
    R=radius(n,inc,150,.0007);ck('n=%d at %g deg radius'%(n,inc),abs(R/r-1)<.01,'%.2f (quoted %.2f)'%(R,r))
    g=[(radius(n,x,24 if n<8 else 16,.0011),float(x)) for x in np.arange(40,70.6,1 if n<8 else 2)];b=min(g);ck('   no sampled inclination 40-70 is more than 3% lower',b[0]>.97*r,'lowest %.2f at %g'%b)
    N=2*n+3;ck('   above N/3 and N^3/560',R>=N/3 and (n<2 or R>=N**3/560))
def hemi(n,deg,nt=12):return min(worst(sats(n,np.radians(deg),t),0.) for t in np.linspace(0,2*np.pi/(2*n+3),nt,endpoint=False)+.0123)
for n in(1,3,6,10,15,25):ck('n=%d open hemispheres hold at least n at 20, 50, 70.5 deg'%n,min(hemi(n,x) for x in(20,50,70.5))>=n)
for n in(20,30,40):ck('n=%d fails at 73 deg'%n,hemi(n,73,24)<n)
rng=np.random.default_rng(5)
def zeros(q,M=4000):   # sign changes per half period of Re[A(e^-is+q e^5is)]+h sin3s
    s=np.linspace(0,np.pi,M+1);f=rng.uniform(0,2*np.pi,(4000,1));h=rng.uniform(-3,3,(4000,1))
    g=np.cos(f-s)+q*np.cos(f+5*s)+h*np.sin(3*s);return (np.diff(np.sign(g),axis=1)!=0).sum(1).max()
def zeros_(q):
    b=0
    for _ in range(3):b=max(b,zeros(q,700))
    return b
ck('at most 3 zeros for q<=1/2',max(zeros_(q) for q in(.05,.2,.35,.45,.499))==3);ck('5 zeros occur for q=0.52, 0.6, 0.9',all(zeros_(q)==5 for q in(.52,.6,.9)))
print('FAILED '+str(bad) if bad else 'ALL PASSED');sys.exit(bool(bad))
