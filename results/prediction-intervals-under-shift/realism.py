import json,sys; from lib import *; from scipy.stats import binom
def cells(name):
    z,s,_,_=prep(name); p=np.random.default_rng(5).permutation(len(z)); A,B=p[:len(p)//2],p[len(p)//2:]
    b=np.array_split(A[np.argsort(z[A],kind="stable")],10)
    Q=np.array([np.quantile(s[i],[.5,.8,.9,.95]) for i in b]); k=float((Q.max(0)/Q.min(0)).max()); out=[]
    ns={(r["ess"],r["alpha"]):r["nstar"] for f in ("ho_nstar_a.json","ho_nstar_b.json") for r in json.load(open(os.path.join(os.path.dirname(D),f))) if r["data"]==name}
    for ess in (.3,.1,.03):
        w,_=tilt(z,ess); q=w[B]/w[B].sum(); sb=s[B]; S=np.sort(sb); m=len(S)
        for al in (.1,.05):
            o=np.argsort(sb); tq=float(sb[o][np.searchsorted(np.cumsum(q[o]),1-al)]); d=dict(data=name,ess=ess,alpha=al,k_hat=k,nstar=ns[ess,al])
            for tag,n in (("min",round(1/al)-1),("lo",int(np.ceil(.8*ns[ess,al])))):
                j=int(np.ceil((1-al)*(n+1)-1e-9))
                # j-th smallest of n source draws >= t  iff  fewer than j draws fall below t
                cov=lambda c:float((q*binom.cdf(j-1,n,np.searchsorted(S,sb/c-1e-12,"left")/m)).sum())
                cd=binom.sf(j-1,n,np.arange(1,m+1)/m); med=float(S[np.searchsorted(cd,.5)])
                d[tag]=dict(n=n,V=float(floors(w,n)[0]),cov=cov(k),cov_no_inflation=cov(1.),length_ratio=k*med/tq)
            out.append(d)
    return out
if __name__=="__main__":
    json.dump(sum((cells(n) for n in ("wine","ccpp","superconduct","bike","communities")),[]),open("realism.json","w"),indent=1)
