"""Re-checks the claim: exact enumeration of the published design (n-2 fair coins), finite n. NumPy only."""
import sys, itertools, hashlib, numpy as np
from fractions import Fraction as F
ok=True
def chk(name,c,info=""):
    global ok; ok&=bool(c); print("PASS" if c else "FAIL",name,info,flush=True)
def design(n):                       # rows: all coin paths, +-1, equally likely; units 1..n -> coin index
    C=np.array(list(itertools.product([1,-1],repeat=n-2)),dtype=np.int8)
    unit=[0]+[k-1 for k in range(2,n-1)]+[n-3]          # units 1,2 share the first coin, n-1,n the last
    unit=[0,0]+list(range(1,n-3))+[n-3,n-3]
    return C,np.array(unit)
def weights(n,e):                    # signed multiplier phi_k for scored units k=2..n
    C,u=design(n);X=C[:,u];cols=[]
    for k in range(1,n):             # 0-based unit k, previous unit k-1
        a,b=u[k-1],u[k]; same=(X[:,k-1]==X[:,k])
        base=2.0 if a==b else 4.0
        L=(C[:,a-1]==C[:,a])*1.0 if a>0 else np.full(len(C),.5)      # block before; missing counts 1/2
        R=(C[:,b+1]==C[:,b])*1.0 if b<n-3 else np.full(len(C),.5)
        cols.append(X[:,k]*same*base*(1+e*(1-L-R)))
    return X,np.array(cols).T
# 1. closed-form autocovariances, exact rational enumeration of 7 fair coins, e=1/3
e=F(1,3);D=[F(0)]*5;S=[F(0)]*5;M=F(0)
def phi(c,j): return c[j]*4*(1+e*(1-(c[j-2]==c[j-1])-(c[j+1]==c[j]))) if c[j-1]==c[j] else F(0)
cs=list(itertools.product([1,-1],repeat=8))
for c in cs:
    p=[phi(c,j) for j in range(2,7)]
    M+=abs(p[0])/len(cs)
    for h in range(5): D[h]+=p[0]*p[h]/len(cs);S[h]+=abs(p[0]*p[h])/len(cs)
S=[s-4 for s in S]
chk("autocovariances",D==[F(76,9),F(25,9),F(-12,9),F(1,9),0] and S==[F(40,9),F(-11,9),F(1,9),0,0] and M==2,str([str(x) for x in D+S]))
J=104/9
# 1b. combinatorial inequality, integers: 104N - Q >= 0 for every vertex sequence (u,v) in {(+-1,0),(0,+-1)}^N
def slack(U,V):
    q=76*(U*U).sum(1)+40*(V*V).sum(1);d=lambda A,h:(A[:,:-h]*A[:,h:]).sum(1) if A.shape[1]>h else 0
    return 104*U.shape[1]-q-(50*d(U,1)-24*d(U,2)+2*d(U,3)-22*d(V,1)+2*d(V,2))
mins=[]
for N in range(1,10):
    z=np.array(list(itertools.product(range(4),repeat=N)));U=np.array([1,-1,0,0])[z];V=np.array([0,0,1,-1])[z];mins.append(int(slack(U,V).min()))
chk("104N-Q>=0, all 4^N sequences, N=1..9",min(mins)>=0,"min slack %s"%mins)
rng=np.random.default_rng(1);z=rng.integers(0,4,(10000,60));zz=np.repeat(rng.integers(0,2,(10000,20)),3,1)
chk("same, 20k random length-60",min(slack(np.array([1,-1,0,0])[q],np.array([0,0,1,-1])[q]).min() for q in (z,zz))>=0)
# 2. finite n: unbiased for every outcome; exact risk of arbitrary outcomes below J/(n-1); HT worst case
rng=np.random.default_rng(57);viol=-9;tests=0
for n in (4,5,6,8,10,12,14):
    N=n-1
    for name,ee in (("HT",0.0),("new",1/3)):
        X,W=weights(n,ee);P,Q=np.maximum(W,0),np.maximum(-W,0)
        b=max(abs(P.mean(0)-1).max(),abs(Q.mean(0)-1).max())
        Z=np.c_[P,-Q]-np.r_[np.ones(N),-np.ones(N)];K=Z.T@Z/len(Z)          # error = Z.(y1,y0)/N
        o=np.ones(2*N);const=o@K@o/N**2
        if name=="HT":
            r=max((y@K@y)/N**2 for y in rng.choice([-1.,1.],(500,2*N)))
            chk(f"n={n} HT",b<1e-12 and abs(const-16*(n-2)/N**2)<1e-9 and r<=const+1e-9,"unbiased, risk at constant outcome %.4f"%const);ht=const
        else:
            Y=np.r_[rng.uniform(-1,1,(750,2*N)),rng.choice([-1.,1.],(750,2*N))]
            v=np.einsum('ij,jk,ik->i',Y,K,Y);worst=v.max()
            for s in range(60):                                           # adversarial: +-1 coordinate ascent
                y=rng.choice([-1.,1.],2*N) if s else np.ones(2*N)
                while True:
                    g=K@y-np.diag(K)*y;y2=y.copy();i=np.argmax(-4*g*y)
                    if -4*g[i]*y[i]<=1e-12:break
                    y[i]*=-1
                worst=max(worst,y@K@y)
            tests+=1560;viol=max(viol,worst/N**2-J/N)
            chk(f"n={n} new",b<1e-12 and worst/N**2<=J/N,"worst found %.4f <= bound %.4f ; HT %.4f ; ratio %.3f"%(worst/N**2,J/N,ht,worst/N**2/ht))
chk("max_violation <= 0 over %d outcome tables"%tests,viol<=0,"%.4f"%viol)
# 3. canary: assignment-dependent weights are not constant
a=weights(8,1/3)[1];print("canary",a.shape,a.dtype,a.min(),a.max(),len(np.unique(a.round(9))),hashlib.sha256(a.tobytes()).hexdigest())
sys.exit(0 if ok else 1)
