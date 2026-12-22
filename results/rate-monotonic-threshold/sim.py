import numpy as np, sys, time
def cands(T,i):
    Ti=T[i]; out=[np.array([Ti])]
    for Tj in np.unique(T[:i+1]):
        lo=int(np.floor(Ti/2/Tj)); hi=int(np.floor(Ti/Tj+1e-12)); k=np.arange(max(lo,1),hi+1); out.append(k*Tj)
    c=np.unique(np.concatenate(out)); return c[(c>Ti/2*(1-1e-12))&(c<=Ti)]
def f_vals(T,V,chunk=2000):
    """1/lambda = max_i min_t sum_{j<=i} V_j a_j(t); V shape (n,m). t restricted to (T_i/2,T_i] (Lemma 1)."""
    T=np.sort(T); n,m=V.shape; best=np.ones(m)
    for i in range(n-1,-1,-1):
        ub=(V[:i+1]*(np.ceil(T[i]/T[:i+1]-1e-12)*T[:i+1]/T[i])[:,None]).sum(0)
        act=np.where(ub>best+1e-13)[0]
        if len(act)==0: continue
        c=cands(T,i)[::-1]; W=V[:i+1][:,act]; mn=ub[act].copy()
        for s in range(0,len(c),chunk):
            t=c[s:s+chunk,None]; A=np.ceil(t/T[None,:i+1]-1e-9)*T[None,:i+1]/t
            mn=np.minimum(mn,(A@W).min(0))
            keep=mn>best[act]+1e-13
            if not keep.any(): break
            act=act[keep];mn=mn[keep];W=W[:,keep]
        else: best[act]=np.maximum(best[act],mn)
    return best
def rta(T,C):
    T=np.asarray(T);
    for i in range(len(T)):
        R=C[:i+1].sum()
        while True:
            if R>T[i]*(1+1e-10): return False
            R2=C[i]+(np.ceil(R/T[:i]-1e-10)*C[:i]).sum()
            if R2<=R*(1+1e-12): break
            R=R2
    return True
def fam(name,n,rng):
    q=(np.arange(n))/n
    if name=='geo2': return 2.0**q
    if name=='logu10': return np.sort(10**rng.random(n))
    if name=='logu100': return np.sort(100**rng.random(n))
    if name=='unif100': return np.sort(1+99*rng.random(n))
    if name=='two': return np.r_[np.ones(n//2),1.5*np.ones(n-n//2)]
    if name=='harm': return np.sort(2.0**rng.integers(0,8,n))
    if name=='nearharm': return np.sort(2.0**rng.integers(0,6,n)*(1+.1*rng.random(n)))
    if name=='wide': return np.sort(10**(6*rng.random(n)))
    if name=='manylev': return np.sort(1.9**rng.integers(0,6,n)*1.0)
if __name__=='__main__':
    rng=np.random.default_rng(1)
    for name in ['geo2','two','manylev','harm','nearharm','logu10','unif100','logu100']:
        for n in (50,200,800):
            t0=time.time(); T=fam(name,n,rng); M=400 if n<800 or name in('geo2','two','manylev','harm') else 100
            E=rng.exponential(size=(n,M)); V=E/E.sum(0)
            lam=1/f_vals(T,V); us=1/f_vals(T,np.full((n,1),1/n))[0]
            print(f'{name:9s} n={n:4d} u*={us:.4f} med={np.median(lam):.4f} rtn*bias={(np.mean(lam)-us)*n**.5:+.3f} rtn*sd={lam.std()*n**.5:.3f} rtn*(q95-q05)={(np.quantile(lam,.95)-np.quantile(lam,.05))*n**.5:.3f} {time.time()-t0:.1f}s',flush=True)
    # exact RTA cross-check
    bad=0;tot=0
    for name in ['geo2','logu10','unif100','nearharm','logu100']:
        T=fam(name,20,rng);E=rng.exponential(size=(20,60));V=E/E.sum(0);lam=1/f_vals(T,V)
        for r in range(60):
            for s in (.999,1.001):
                tot+=1; bad+= rta(T,lam[r]*s*V[:,r]*T)!=(s<1)
    print('RTA mismatches',bad,'of',tot)
