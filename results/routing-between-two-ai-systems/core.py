"""Sharp limits on per-item routing gain from one run per item, and helpers."""
import os
for v in("OMP","OPENBLAS","MKL","NUMEXPR"): os.environ.setdefault(v+"_NUM_THREADS","2")
import numpy as np, json, glob
HERE=os.path.dirname(os.path.abspath(__file__))
def table(y1,y2):
    y1=np.asarray(y1,float);y2=np.asarray(y2,float)
    return np.array([(y1*y2).mean(),(y1*(1-y2)).mean(),((1-y1)*y2).mean(),((1-y1)*(1-y2)).mean()])  # n11,n10,n01,n00
def lower(t):  return max(0.0,min(t[1],t[2])-np.sqrt(t[0]*t[3]))
def upper(t):  return min(t[1],t[2])
def gain(p1,p2,w=None):
    p1=np.asarray(p1,float);p2=np.asarray(p2,float);w=np.full(len(p1),1/len(p1)) if w is None else np.asarray(w)
    return float(w@np.maximum(p1,p2)-max(w@p1,w@p2))
def attain(t):
    """Population (p1,p2,weight) with exactly table t and gain lower(t). WLOG n10>=n01."""
    n11,n10,n01,n00=t; sw=n01>n10
    if sw: n10,n01=n01,n10
    g=np.sqrt(n11*n00); S=(np.sqrt(n11)+np.sqrt(n00))**2; s=np.sqrt(n11)/np.sqrt(S) if S>0 else .5
    if n01>=g: P=[(1,0,n10-g),(0,1,n01-g),(s,s,S)]
    else:
        w=n01*S/g; P=[(s,s,w),(1,1,n11-w*s*s),(0,0,n00-w*(1-s)**2),(1,0,n10-n01)]
    P=np.array(P,float)
    return (P[:,1],P[:,0],P[:,2]) if sw else (P[:,0],P[:,1],P[:,2])
def table_of(p1,p2,w):
    return np.array([w@(p1*p2),w@(p1*(1-p2)),w@((1-p1)*p2),w@((1-p1)*(1-p2))])
def lcb(t,N,z):
    """delta-method one-sided lower limit for min(n01,n10)-sqrt(n11 n00)"""
    n11,n10,n01,n00=t; g=np.zeros(4); g[1 if n10<n01 else 2]=1
    r=np.sqrt(max(n11*n00,1e-12)); g[0]=-n00/(2*r); g[3]=-n11/(2*r)
    v=(g*g)@t-(g@t)**2
    return min(n01,n10)-np.sqrt(n11*n00)-z*np.sqrt(max(v,0)/N)
def load_routing(name):
    import numpy as np
    return np.load(f"{HERE}/data/routing/{name}.npz",allow_pickle=False)
def load_swe(split,N):
    D={}
    for f in sorted(glob.glob(f"{HERE}/data/swe/{split}/*.json")):
        d=json.load(open(f)); r=d.get("resolved")
        if isinstance(r,list): D[os.path.basename(f)[:-5]]=set(r)
    ids=sorted(set().union(*D.values())); names=list(D)
    Y=np.zeros((len(names),N),dtype=np.uint8); ix={k:i for i,k in enumerate(ids)}
    assert len(ids)<=N
    for a,n in enumerate(names):
        for k in D[n]: Y[a,ix[k]]=1
    return names,Y
