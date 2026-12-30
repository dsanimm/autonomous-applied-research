"""Closed-form sale-cycle calculation and direct recurrence checks, no scanner inputs."""
import itertools
import json
from pathlib import Path
import numpy as np
from scan import NAMES, splice, tornqvist
from size import drift

SHAPES = [(L,k) for L in range(3,13) for k in range(1,min(3,L-1)+1)]
PARAMS = list(itertools.product([.1,.2,.3,.4], [.25,.5,.75], [.05,.1,.25,.5]))


def cycles(W,L,k,d,r,b):
    # Only transitions into and out of month zero have a price change.
    share_drop = r*b*(1-b)/(1-r*b)
    j = np.arange(1,W)
    def depleted(i):
        return ((i%L>0) & (i%L<=k)).astype(int)
    S = -0.5*(-np.log1p(-d))*share_drop*(depleted(j)-depleted(-j))
    D = (S+S[::-1])/W
    mean = D.mean()
    return np.array([D[0],D[-1],D[(W-1)//2-1],mean,mean,mean,mean])


def direct(W,L,k,d,r,b):
    q = np.tile([b,1-b],(L,1))
    q[0,0] *= 1+k*r
    q[1:k+1,0] *= 1-r
    assert np.allclose(q.mean(0),[b,1-b])
    v = q.copy()
    v[0,0] *= 1-d
    P = tornqvist(v,q)
    by_lag = drift(P,W)
    i = np.arange(3*W+L)%L
    x = splice(P[np.ix_(i,i)],W)
    # Differences of the actual published series, with the theorem's weights.
    out = []
    for name in NAMES:
        m = {'WISP':W-1,'HASP':(W-1)//2,'meanpub':W-1}.get(name,1)
        w = np.arange(1,m+1) if name=='meanpub' else np.ones(m)
        out.append(np.average(x[name][-m:]-x[name][-m-L:-L],weights=w))
    assert np.allclose(out,[by_lag['move']]*2+[by_lag['half']]+[by_lag['mean']]*4,atol=1e-11,rtol=0)
    return np.array(out)


def evaluate(W):
    errors = []
    for L,k in SHAPES:
        for r in (.5,0):
            args = W,L,k,.3,r,.25
            x = direct(*args)
            errors.append(max(abs(x-cycles(*args))))
            if not r:
                assert max(abs(x)) < 1e-12
            elif L==12 and k==1:
                assert x[0] < -1e-5 and abs(x[3]) < 1e-12
    assert max(errors) < 1e-9
    grid = [(L,k,*p) for L,k in SHAPES for p in PARAMS]
    y = np.array([cycles(W,*p)*1200/p[0] for p in grid])
    stats = {}
    for name,z in zip(NAMES,y.T):
        ix = abs(z).argmax()
        stats[name] = dict(abs_q10_median_q90=np.quantile(abs(z),[.1,.5,.9]).tolist(),
                           max_abs=abs(z[ix]),signed=z[ix],L_k_d_r_b=grid[ix],
                           zero_count=int((abs(z)<1e-12).sum()))
    return dict(count=len(grid),max_cycle_error=max(errors),splices=stats)


if __name__=='__main__':
    report = {W:evaluate(W) for W in (13,25)}
    Path(__file__).with_name('stockup.json').write_text(json.dumps(report,indent=2)+'\n')
    for W,t in report.items():
        print(W,t['count'],t['max_cycle_error'])
        for n in ['move','half','mean']:
            print(n,t['splices'][n])
