"""Second route, no import from lib.py: own loaders, PCA by eigendecomposition, tilt by root finding,
V = E[R(B)], B~Beta(1,n), R = best ROC curve (quadrature); infinite-set rate by fresh simulation of weights only."""
import sys,json,os,csv,zipfile
import xml.etree.ElementTree as ET
import numpy as np
from scipy.optimize import brentq
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),"data")
def table(p,sep=",",drop=0):
    with open(f"{D}/{p}",newline="") as f: return list(csv.reader(f,delimiter=sep))
def inputs(nm):
    if nm=="wine": return np.vstack([np.array(table(f"d186/winequality-{c}.csv",";")[1:],float)[:,:11] for c in ("red","white")])
    if nm=="ccpp":
        t="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"; r=ET.fromstring(zipfile.ZipFile(f"{D}/d294/CCPP/Folds5x2_pp.xlsx").read("xl/worksheets/sheet1.xml")).iter(t+"row")
        return np.array([[c.find(t+"v").text for c in x.iter(t+"c")] for x in list(r)[1:]],float)[:,:4]
    if nm=="superconduct": return np.loadtxt(f"{D}/d464/train.csv",delimiter=",",skiprows=1)[:,:-1]
    if nm=="bike":
        t=table("d275/hour.csv"); h=t[0]; A=lambda c:np.array([r[h.index(c)] for r in t[1:]],float)
        return np.column_stack([A(c) for c in ("season","mnth","hr","holiday","weekday","workingday","weathersit","temp","atemp","hum","windspeed")]+[np.sin(np.pi*A("hr")/12),np.cos(np.pi*A("hr")/12)])
    X=np.array([[np.nan if v=="?" else float(v) for v in r[5:-1]] for r in table("d183/communities.data")]); return X[:,~np.isnan(X).any(0)]
def direction(nm):
    X=inputs(nm); p=np.random.default_rng(0).permutation(len(X)); tr,po=X[p[:len(p)//2]],X[p[len(p)//2:]]
    mu,sd=tr.mean(0),tr.std(0)+1e-9; _,v=np.linalg.eigh(np.cov(((tr-mu)/sd).T)); v=v[:,-1]; v=v*np.sign(v[np.argmax(abs(v))]); return ((po-mu)/sd)@v
def tiltw(z,ess):
    g=lambda b:np.exp(b*(z-z.max())); e=lambda b:g(b).mean()**2/(g(b)**2).mean()-ess
    w=g(brentq(e,0,50,xtol=1e-13)); return w/w.mean()
NODES,WTS=np.polynomial.legendre.leggauss(4000); NODES=(NODES+1)/2; WTS=WTS/2
def V(w,n):
    R=np.r_[0,np.cumsum(np.sort(w)[::-1])/len(w)]; return float(WTS@np.interp(1-NODES**(1/n),np.arange(len(w)+1)/len(w),R))
def nstar(w,a):
    lo,hi=1,20000
    while lo<hi:
        k=(lo+hi)//2; lo,hi=(lo,k) if V(w,k)<=a else (k+1,hi)
    return lo
def inf_rate(w,n,a,reps,rng):
    c=0; b=max(1,min(500,400000//n)); q=w/w.sum(); done=0
    while done<reps:
        t=rng.choice(w,b,p=q); c+=(t*(1-a)>a*w[rng.integers(0,len(w),(b,n))].sum(1)).sum(); done+=b
    return c/done
if __name__=="__main__":
    H=os.path.dirname(D); out=[]; rng=np.random.default_rng(2024)
    S={(r["data"],r["ess"],r["alpha"]):r for f in ("ho_nstar_a.json","ho_nstar_b.json") for r in json.load(open(f"{H}/{f}"))}
    for nm in sys.argv[2:]:
        z=direction(nm)
        for (d,ess,al),r in S.items():
            if d!=nm: continue
            w=tiltw(z,ess); k=nstar(w,al); o=dict(data=nm,ess=ess,alpha=al,nstar=k,nstar_saved=r["nstar"])
            if "hi" in r:
                n=r["n_lo"]; v=V(w,n); i=inf_rate(w,n,al,40000,rng); o.update(V_lo=v,V_lo_saved=r["V_lo"],inf_lo=i,inf_lo_saved=r["wcp_inf_lo"],ratio=i/(v-al),inf_hi=inf_rate(w,r["n_hi"],al,40000,rng),inf_hi_saved=r["hi"]["wcp_infinite"])
            out.append(o); print({a:(round(b,4) if isinstance(b,float) else b) for a,b in o.items()},flush=True)
    json.dump(out,open(sys.argv[1],"w"),indent=1)
