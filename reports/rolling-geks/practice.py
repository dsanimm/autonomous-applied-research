"""Scanner statistics for verify.py."""
import json
from pathlib import Path
import sys
from statistics import NormalDist
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from scan import NAMES, splice, tornqvist
from fresh import CATS, BASE, fixture

OLD = 'woat wfsf wcra wptw wdid wfrd wbat wlnd'.split()
WINDOWS = ('13','25')
B = ['mean','WISP','HASP','meanpub']


def date(m):
    return f'{m//12}-{m%12+1:02}'


def metrics(V,Q,months):
    present = (V>0)&(Q>0)
    overlap = present.astype(np.int32) @ present.T
    if overlap.min()<1:
        return {'excluded':'empty bilateral match'}
    P = tornqvist(V,Q)
    full = P.mean(0)
    full -= full[0]
    chain = np.r_[0,np.cumsum(P.diagonal(1))]
    def end(x):
        return 100*(x-full)[-12:].mean()
    def annual(x):
        return 100*(x[36:]-x[24:-12])
    out = dict(min_overlap=int(overlap.min()), chain_full=end(chain))
    for W in WINDOWS:
        x = splice(P,int(W))
        levels = {n:end(x[n]) for n in NAMES}
        gap = (levels['move']+levels['window'])/2-np.mean([levels[n] for n in B])
        rates = np.array([annual(x[n]) for n in NAMES])
        spread = np.ptp(rates,axis=0)
        at = spread.argmax()
        out[W] = dict(gap=gap, levels=levels,
                      range7=np.median(spread), peak=spread[at], peak_month=date(months[36+at]),
                      peak_pair=[NAMES[rates[:,at].argmin()],NAMES[rates[:,at].argmax()]],
                      range6=np.median(np.ptp(np.delete(rates,NAMES.index('half'),axis=0),axis=0)),
                      move_mean=np.median(abs(annual(x['move'])-annual(x['mean']))),
                      vs_full=dict(zip(NAMES,np.median(abs(rates-annual(full)),axis=1))))
    g = out['13']['gap']
    a = out['13']['levels']
    out['passed'] = [bool(np.ptp([a[n] for n in B])<abs(g)), bool(g*out['chain_full']>0),
                     bool(abs(a['move']-a['window'])<abs(g))]
    return out


def load_panel(file,old=False):
    with np.load(file,allow_pickle=False) as z:
        V,Q,m = z['V'],z['Q'],z['months']
        info = dict(observed=len(m),missing=[date(t) for t in range(m[0],m[-1]+1) if t not in m])
        if not old:
            info.update(sha256=str(z['sha256']),rows=int(z['rows']),kept=int(z['kept']))
            ix = max(np.split(np.arange(len(m)),np.where(np.diff(m)>1)[0]+1),key=len)
            V,Q,m = V[ix],Q[ix],m[ix]
    info.update(start=date(m[0]),end=date(m[-1]),T=len(m),products=int((V>0).any(0).sum()))
    if len(m)<48:
        info['excluded'] = 'short span'
        return info
    info.update(metrics(V,Q,m))
    if not old and 'excluded' not in info:
        keep = ((V>0)&(Q>0)).all(0)
        info.update(survivors=int(keep.sum()),coverage=V[:,keep].sum()/V.sum())
        if keep.sum()>=2:
            info['balanced'] = metrics(V[:,keep],Q[:,keep],m)
    return info


def summarize(data):
    n = len(data)
    if n==0:
        return dict(n=0)
    rows = list(data.values())
    idx = np.random.default_rng(4204).integers(n,size=(10000,n))
    def interval(x,other=None):
        x = np.array(x)
        mid = np.median(x)
        draws = np.median(x[idx],axis=1)
        if other is not None:
            y = np.array(other)
            mid -= np.median(y)
            draws -= np.median(y[idx],axis=1)
        return [mid,*np.quantile(draws,[.025,.975])]
    z = NormalDist().inv_cdf(.975)
    def wilson(k):
        p = k/n
        rad = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))
        return [int(k),*((p+z*z/(2*n)+s*rad)/(1+z*z/n) for s in (-1,1))]
    counts = np.sum([r['passed'] for r in rows],axis=0)
    gaps = {w:[abs(r[w]['gap']) for r in rows] for w in WINDOWS}
    diff = interval(gaps['25'],gaps['13'])
    out = dict(n=n,P123=[wilson(k) for k in counts],gap_difference=diff,
               joint=bool(n>=12 and min(counts)>=.75*n and diff[0]<0))
    for w in WINDOWS:
        peak = max(data,key=lambda c:data[c][w]['peak'])
        s = dict(abs_gap=interval(gaps[w]),peak=[peak,data[peak][w]['peak']],
                 vs_full={a:interval([r[w]['vs_full'][a] for r in rows]) for a in NAMES})
        for metric in ('range7','range6','move_mean'):
            s[metric] = interval([r[w][metric] for r in rows])
        out[w] = s
    return out
