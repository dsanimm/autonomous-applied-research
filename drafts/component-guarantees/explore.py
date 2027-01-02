import numpy as np, itertools
rng=np.random.default_rng(0)
def tight(D,f):
    N=len(D); off=~np.eye(N,dtype=bool)
    for u in rng.permutation(N):
        f[u]=max(D[u,u]/2, max(D[u,v]-f[v] for v in range(N) if v!=u))
    return f
def prod(Ds):
    idx=list(itertools.product(*[range(len(d)) for d in Ds]))
    return idx,np.array([[sum(d[a[k]][b[k]] for k,d in enumerate(Ds)) for b in idx] for a in idx],float)
def line(a,b,g): return [[0,a,a+b+2*g],[a,0,b],[a+b+2*g,b,0]]
def run(name,Ds,T=4000):
    idx,D=prod(Ds); N=len(idx); pos={x:i for i,x in enumerate(idx)}
    bad=0;best=0;bf=None
    for _ in range(T):
        # random valid start: f = random + what is needed
        f=rng.random(N)*D.max()*rng.choice([.3,.6,1,1.5])
        need=max(0,(D-f[:,None]-f[None,:]).max())
        f=tight(D,f+need/2)
        assert (D-f[:,None]-f[None,:]).max()<1e-9
        # separability: f(a,b)-f(a,0)-f(0,b)+f(0,0)  (first coordinate vs the rest)
        m=max(abs(f[i]-f[pos[(x[0],)+(0,)*(len(x)-1)]]-f[pos[(0,)+x[1:]]]+f[0]) for i,x in enumerate(idx))
        bad+=m>1e-7
        if m>best: best,bf=m,f.copy()
    print(f"{name:45s} nonsep {bad}/{T} max mixed diff {best:.3f}",end=' ')
    if bad: print({x:round(v,3) for x,v in zip(idx,bf)})
    else: print()
two=lambda d:[[0,d],[d,0]]
if __name__=='__main__':
    run('line x line',[line(1,1.3,0),line(.7,1,0)])
    run('3 two-point',[two(1)]*3)
    for (a,b,g,d) in [(1,1,1,1),(1,1,.1,1),(1,1,1,.1),(1,1,1,10),(0,0,1,1),(0,1,1,1),(0,0,1,.1),(0,0,1,10),(1,5,.1,.3),(10,10,.1,1),(10,10,.1,10)]:
        run(f'nonline a={a} b={b} g={g} x two({d})',[line(a,b,g),two(d)])
