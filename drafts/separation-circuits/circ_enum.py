# Exhaustive enumeration of all routings of N units (destinations 0..N-1 units, N = C, N+1 = T).
# For every routing get counts a[k], b[k] of spanning forests (k conc choices) with feed unit 0 draining to C / T.
import os
for v in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import sys, itertools, numpy as np
N=int(sys.argv[1]) if len(sys.argv)>1 else 0
def run(N, chunk=200000):
    M=N+2; tot=M**(2*N); res={}
    pw=[M**i for i in range(2*N)]
    for s in range(0,tot,chunk):
        idx=np.arange(s,min(s+chunk,tot))
        d=np.stack([(idx//pw[i])%M for i in range(2*N)],1).astype(np.int8) # col 2i conc,2i+1 tail
        # acyclic routing test
        n=len(idx); key=np.zeros(n,np.int64)
        for ch in itertools.product((0,1),repeat=N):   # 0 conc,1 tail
            f=np.empty((n,M),np.int8); f[:,N]=N; f[:,N+1]=N+1
            for i in range(N): f[:,i]=d[:,2*i+ch[i]]
            g=f
            for _ in range(3): g=np.take_along_axis(g,g.astype(np.intp),1)
            ok=(g>=N).all(1); k=N-sum(ch)
            key+= np.where(ok&(g[:,0]==N), 11**k,0)+np.where(ok&(g[:,0]==N+1), 11**(N+1+k),0)
        # cyc: does the routing digraph contain a cycle
        adj=np.zeros((n,N),np.int64)
        for i in range(N):
            for c in(0,1):
                x=d[:,2*i+c]; adj[:,i]|=np.where(x<N,1<<x.astype(np.int64),0)
        alive=np.full(n,(1<<N)-1)
        for _ in range(N):
            na=np.zeros(n,np.int64)
            for i in range(N): na|=np.where((adj[:,i]&alive)!=0,1<<i,0)
            alive=na&alive
        key=key*2+(alive!=0)
        u,ix,ct=np.unique(key,return_index=True,return_counts=True)
        for a,b,c in zip(u,ix,ct):
            a=int(a)
            if a in res: res[a][1]+=int(c)
            else: res[a]=[d[b].tolist(),int(c)]
    return res
def dec(key,N):
    cyc=key&1; key>>=1; v=[]
    for _ in range(2*N+2): v.append(key%11); key//=11
    return v[:N+1],v[N+1:],cyc
def slopes(a,b,N):
    P=np.polynomial.polynomial; A=np.zeros(1);B=np.zeros(1)
    for k in range(N+1):
        t=P.polymul(P.polypow([0,1],k),P.polypow([1,-1],N-k)); A=P.polyadd(A,a[k]*t);B=P.polyadd(B,b[k]*t)
    D=P.polysub(A,B)
    D=np.trim_zeros(np.where(abs(D)<1e-12,0,D),'b'); out=[]
    if len(D)<2: return out
    for r in P.polyroots(D):
        if abs(r.imag)<1e-7 and 1e-6<r.real<1-1e-6:
            r=r.real; Ar,Br=P.polyval(r,A),P.polyval(r,B); S=Ar+Br
            out.append(((P.polyval(r,P.polyder(A))*Br-Ar*P.polyval(r,P.polyder(B)))/S**2,r))
    return out
if __name__=="__main__":
    nm=lambda x:'C' if x==N else 'T' if x==N+1 else str(x)
    L=[]; R=run(N)
    for key,(d,c) in R.items():
        a,b,cy=dec(key,N)
        for s,r in slopes(a,b,N): L.append((s,r,cy,c,a,b,[nm(x) for x in d]))
    L.sort(key=lambda t:-t[0]); print("N",N,"classes",len(R))
    for cy in(1,0):
        print("recycle" if cy else "no recycle")
        for t in [t for t in L if t[2]==cy][:6]: print(" %.6f p=%.5f cnt=%d a=%s b=%s %s"%(t[0],t[1],t[3],t[4],t[5],' '.join(t[6])))
