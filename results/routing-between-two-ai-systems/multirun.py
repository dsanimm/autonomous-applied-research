from core import *
import sys,itertools,time
from scipy.optimize import linprog
from scipy.stats import binom
def sharp(p1,p2,r,G=30):
    """sharp [min,max] gain given the exact r-run-per-system law of the population (p1,p2) (values on multiples of 1/G)"""
    g=np.arange(G+1)/G;F=np.array([binom.pmf(k,r,g) for k in range(r+1)])   # (r+1,G+1)
    W=np.zeros((G+1,G+1));np.add.at(W,(np.rint(p1*G).astype(int),np.rint(p2*G).astype(int)),1/len(p1))
    A=np.array([np.outer(F[a],F[b]).ravel() for a in range(r+1) for b in range(r+1)]);b=A@W.ravel()
    c=np.maximum.outer(g,g).ravel();best=max(p1.mean(),p2.mean());o=[]
    for s in(1,-1):
        q=linprog(s*c,A_eq=A,b_eq=b,method="highs");o.append(s*q.fun-best if q.status==0 else np.nan)
    return o
def floor(r,G=400):
    """max gap in E|x-1/2| /... between two laws of p1 with same r moments, p2=1/2 : gap in gain"""
    x=np.linspace(0,1,G+1);V=np.array([np.polynomial.chebyshev.chebval(2*x-1,np.eye(r+1)[k]) for k in range(r+1)])
    n=G+1;c=np.r_[np.abs(x-.5),-np.abs(x-.5)]/2
    A=np.block([[V,-V],[np.ones(n),np.zeros(n)]]);b=np.r_[np.zeros(r+1),1]
    return -linprog(-c,A_eq=A,b_eq=b,method="highs").fun
if __name__=="__main__":
    if sys.argv[1]=="floor":
        for r in(1,2,3,4,6,8,10,16,20): 
            f=floor(r);k=np.arange(r+1);q=binom.pmf(k,r,.5);plug=(np.maximum.outer(k,k)*np.outer(q,q)).sum()/r-.5
            print(r,"floor gap %.4f  r*gap %.4f | plug-in max-of-means bias at p=1/2 %.4f"%(f,r*f,plug))
    else:
        for a in sys.argv[1:]:
            n,ch=a.split(":");B=load_routing(n)[ch].astype(float);P=B.mean(2);M,N,R=B.shape;t0=time.time()
            pr=list(itertools.combinations(range(M),2));H=np.array([gain(P[i],P[j]) for i,j in pr])
            for r in(1,2,3,5):
                S=np.array([sharp(P[i],P[j],r) for i,j in pr])
                print(f"{n} r={r}: median interval [{np.median(S[:,0])*100:.2f},{np.median(S[:,1])*100:.2f}] width {np.median(S[:,1]-S[:,0])*100:.2f}pt; lower>0.01pt {(S[:,0]>1e-4).sum()}/{len(pr)}; sum lower/sum H {S[:,0].sum()/H.sum():.2f}; outside {((H<S[:,0]-1e-7)|(H>S[:,1]+1e-7)).sum()} nan {np.isnan(S).sum()}")
            # same-model rerun control: true gain exactly 0; and conditional independence across systems at same draw index
            T=[table(B[m,:,r],B[m,:,r+1]) for m in range(M) for r in range(0,R-1,2)]
            print("  same-model reruns: mean apparent gain %.2fpt, max one-run lower bound %.3f pt"%(100*np.mean([upper(t) for t in T]),100*max(lower(t) for t in T)))
            d=[np.mean([table(B[i,:,r],B[j,:,r]) for r in range(R)],0)-table_of(P[i],P[j],np.full(N,1/N)) for i,j in pr]
            print("  same-index minus product table, max abs cell %.4f"%np.abs(d).max(), "time",round(time.time()-t0,1))
