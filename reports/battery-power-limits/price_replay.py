import json,sys,datetime as dt
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import diags,hstack,identity
from pathlib import Path
# Energy-Charts format, Germany-Luxembourg. One MW each way.
def value(price,hours,capacity,shared):
    n=len(price)
    # State x in units of grid energy needed to charge. Free terminal state.
    H=diags(hours)
    flow=diags([np.ones(n),-np.ones(n-1)],[0,-1],shape=(n,n)) if n>1 else identity(n)
    limit=hstack([identity(n),identity(n),0*H]) if shared else None
    solution=linprog(np.r_[hours*price,-hours*price,np.zeros(n)],
        A_ub=limit,b_ub=np.ones(n) if shared else None,
        A_eq=hstack([-H,H/.85,flow]),b_eq=np.zeros(n),
        bounds=[(0,1)]*(2*n)+[(0,capacity)]*n,method='highs')
    if not solution.success:raise RuntimeError(solution.message)
    return -solution.fun
data=json.loads(Path(sys.argv[1]).read_bytes())
t=np.array(data['unix_seconds'])
p=np.array(data['price'],dtype=float)
assert np.isfinite(p).all() and len(t)==len(p)
days=(t+3600)//86400
h=np.diff(np.r_[t,dt.datetime(2025,12,31,23,tzinfo=dt.timezone.utc).timestamp()])/3600
assert set(h)=={.25,1.} and h.sum()==8760
for S in (1,2,4):
    a,b=[value(p,h,S,x) for x in (False,True)]
    print(S,a,b,100*(a/b-1),flush=True)
results=[]
for day in np.unique(days):
    ix=days==day
    assert h[ix].sum()==24
    b=value(p[ix],h[ix],2,True)
    if b>20:
        a=value(p[ix],h[ix],2,False)
        results.append((100*(a/b-1),str(dt.date(1970,1,1)+dt.timedelta(days=int(day))),a,b))
print(len(results),sorted(results,reverse=True)[:3])
