"""Re-checks the claim: (1) exact rational checks of the theorem, (2) recomputation on the saved public data, (3) preregistered tests on saved results."""
import sys,json,itertools,os; from fractions import Fraction as Fr; from lib import *
H=os.path.dirname(os.path.abspath(__file__)); bad=[]
def ck(n,c,info=""): print("PASS" if c else "FAIL",n,info); (None if c else bad.append(n))
# ---- 1a. three routes to V in exact arithmetic: E[max]/(n+1) by enumeration; integral of ROC; outranking probability with random ties
cnt,q=(3,2,1),(Fr(1,4),Fr(1,3),Fr(5,12)); p=[Fr(c,6) for c in cnt]; w=[a/b for a,b in zip(q,p)]
def V_enum(n): return sum(np.prod([p[i] for i in t])*max(w[i] for i in t) for t in itertools.product(range(3),repeat=n+1))/(n+1)
def V_rocx(n):  # sum over types of w * integral of a^n on that type's rank interval
    F=[Fr(0)]
    for x in p: F.append(F[-1]+x)
    return sum(w[i]*(F[i+1]**(n+1)-F[i]**(n+1)) for i in range(3))/(n+1)
def V_rank(n):
    t=Fr(0)
    for x in range(3):
        for c in itertools.product(range(3),repeat=n):
            if max(c)<=x: t+=q[x]*np.prod([p[i] for i in c])*Fr(1,1+sum(i==x for i in c))
    return t
ck("three exact routes to V agree",all(V_enum(n)==V_rocx(n)==V_rank(n) for n in (1,2,3,4)),str([str(V_enum(n)) for n in (1,2,3)]))
# ---- 1b. lower-bound construction run against concrete finite rules, exact (n=2)
def attack(U,N):
    typ=[k for k,c in enumerate(cnt) for _ in range(c*N//6)]; L=[]
    for t in range(N):
        sup=0
        for i,j in itertools.product(range(t),repeat=2): sup=max(sup,U(((typ[i],L[i]),(typ[j],L[j])),typ[t]))
        L.append(int(sup)+1)
    miss=Fr(0)
    for t in range(N):
        for i,j in itertools.product(range(N),repeat=2):
            if L[t]>U(((typ[i],L[i]),(typ[j],L[j])),typ[t]): miss+=w[typ[t]]
    return miss/N**3
W=[float(x) for x in w]
rules={"max":lambda c,x:max(y for _,y in c),"1000*max+7":lambda c,x:1000*max(y for _,y in c)+7,"50*sum+x":lambda c,x:50*sum(y for _,y in c)+x,
 "scale by test weight":lambda c,x:max(y*(1+int(10*W[x]/W[g])) for g,y in c)+x}
for nm,U in rules.items():
    m=[attack(U,N) for N in (12,24)]; ck("attack on '%s' approaches or beats V"%nm,all(float(a)>=float(V_enum(2))-1.5/N for a,N in zip(m,(12,24))) and m[1]>=m[0] and all(a==sum(w[ty]*Fr(t,N)**2/N for t,ty in enumerate([k for k,c in enumerate(cnt) for _ in range(c*N//6)])) for a,N in zip(m,(12,24))),"%.4f %.4f V=%.4f"%(m[0],m[1],V_enum(2)))
# ---- 1c. upper bound: max-score rule under random label laws
rng=np.random.default_rng(1); worst=0
for _ in range(4000):
    n=int(rng.integers(1,6)); K=rng.dirichlet(np.full(8,rng.choice([.03,.1,.5])),3); F=np.cumsum(np.array([float(a) for a in p])@K)
    Fm=np.r_[0,F[:-1]]  # strict exceedance: a tie with the calibration maximum is covered
    worst=max(worst,(np.array([float(a) for a in q])@K@Fm**n)-float(V_rocx(n)))
ck("max-score miss never exceeds V over 4000 random label laws",worst<=1e-12,"max excess %.2e"%worst)
# ---- 2. recompute from data
R={}
for f in ("ho_nstar_a.json","ho_nstar_b.json"):
    for r in json.load(open(os.path.join(H,f))): R[r["data"],r["ess"],r["alpha"]]=r
T=json.load(open(os.path.join(H,"ho_tilt.json"))); e=0; e2=0
for nm in ("communities","ccpp"):
    z,s,_,_=prep(nm)
    for r in T:
        if r["data"]==nm:
            ww,_=tilt(z,r["ess"]); e=max(e,abs(floors(ww,r["n"])[0]-r["V"]),abs(V_roc(ww,r["n"])-r["V"])); e2=max(e2,abs(miss_max(s,ww,r["n"])[1]-r["miss_max_score"]))
ck("V and real-data miss reproduced (order-statistic and ROC routes)",e<1e-9 and e2<1e-9,"%.1e %.1e"%(e,e2))
z,s,_,_=prep("wine"); ww,_=tilt(z,.03); r=R["wine",.03,.1]; h=simulate(s,ww,r["n_hi"],.1,r["a"],np.random.default_rng(99),4000)
ck("fresh-seed wine cell",h["re_infinite"]==0 and h["re_cov"]>=.89 and abs(h["wcp_infinite"]-r["hi"]["wcp_infinite"])<.02,str({k:round(v,3) for k,v in h.items()}))
# ---- 3. preregistered tests
C=[r for r in R.values() if "hi" in r]; print(len(C),"of",len(R),"cells run")
ck("P1 miss<=V",all(r["miss_max_score"]<=r["V"]+1e-9 for r in T),"%d cells"%len(T))
ck("P2 finite and covered",all(r["hi"]["re_infinite"]==0 and r["hi"]["re_cov"]>=1-r["alpha"]-.01 for r in C),"min slack %.4f"%min(r["hi"]["re_cov"]-1+r["alpha"] for r in C))
ra=[r["wcp_inf_lo"]/r["floor_lo"] for r in C]; ck("P3 WCP infinite rate >=3x floor in >=80%",np.mean(np.array(ra)>=3)>=.8,"share %.2f median %.1f range %.1f-%.1f"%(np.mean(np.array(ra)>=3),np.median(ra),min(ra),max(ra)))
sd=[abs(r["adv_miss_lo"]-r["V_lo"])/np.sqrt(r["V_lo"]*(1-r["V_lo"])/r["reps"]) for r in C]; ck("P3 attack reaches V (4 SE)",max(sd)<4,"max z %.2f"%max(sd))
v=[r["V_at_ess_rule"]/r["alpha"] for r in C]; ck("P4 rule of thumb infeasible in >=80%",np.mean(np.array(v)>1)>=.8,"share %.2f median V/alpha %.2f"%(np.mean(np.array(v)>1),np.median(v)))
print("WCP infinite at 1.25 n*: median %.4f max %.4f; length ratio adjusted/WCP medians: %s"%(np.median([r["hi"]["wcp_infinite"] for r in C]),max(r["hi"]["wcp_infinite"] for r in C),sorted(round(r["hi"]["re_medlen"]/r["hi"]["wcp_medlen"],2) for r in C)))
o=[(r["opt_k"],r["opt_inf_lo"],r["floor_lo"],r["wcp_inf_lo"]) for r in C if "opt_k" in r]; print("floor-attaining rule k=1 cells: %d of %d; ratios to floor %s"%(sum(a[0]==1 for a in o),len(C),[round(a[1]/a[2],2) for a in o if a[0]==1]))
nat=json.load(open(os.path.join(H,"ho_natural.json"))); L=[r["data"] for r in nat if r["n"]==200 and r["lower95"]>.1]; print("P5 (separate):",L,"PASS" if len(L)>=2 else "NOT MET")
# ---- 4. second route (recheck.py: no lib.py import) and the realistic relaxation (relaxation.md)
import recheck, realism
A=[r for f in ("recheck_a.json","recheck_b.json") for r in json.load(open(os.path.join(H,f)))]; Q=sorted(r["ratio"] for r in A if "ratio" in r)
ck("second route: all 30 n* equal, ratios to floor",len(A)==30 and all(r["nstar"]==r["nstar_saved"]==R[r["data"],r["ess"],r["alpha"]]["nstar"] for r in A) and 4.6<Q[0]<4.7 and 21.7<Q[-1]<21.9,"n* %d-%d, ratio %.1f-%.1f"%(min(r["nstar"] for r in A),max(r["nstar"] for r in A),Q[0],Q[-1]))
zz=recheck.direction("communities"); ck("second route recomputed live (communities)",all(recheck.nstar(recheck.tiltw(zz,e_),a_)==R["communities",e_,a_]["nstar"] for e_ in (.3,.1,.03) for a_ in (.1,.05)))
# known scale bound k: exact miss of {s<=k max s_i}; scores s=S0*m, m in {1..k} depending on the input type, S0 any discrete law; target may be ANY mix of types
worst=0; rng=np.random.default_rng(4)
for _ in range(3000):
    n=int(rng.integers(1,8)); k=int(rng.integers(1,6)); v=np.sort(rng.choice(200,6,replace=False))+1; f=rng.dirichlet(np.full(6,rng.choice([.1,.5,1.]))); m=rng.integers(1,k+1,3); pt=rng.dirichlet(np.ones(3)); qt=rng.dirichlet(np.full(3,.2))
    src=np.concatenate([v*a for a in m]); sp=np.concatenate([f*b for b in pt]); worst=max(worst,sum(qt[t]*f[j]*sp[k*src<v[j]*m[t]].sum()**n for t in range(3) for j in range(6))-1/(n+1))
ck("known scale bound: miss <= 1/(n+1) under any shift, 3000 random laws",worst<=1e-12,"max excess %.1e"%worst)
ck("known scale bound: lower-bound instance tends to 1/(n+1)",all(0<Fr(1,n+1)-sum(Fr(t-1,M)**n for t in range(1,M+1))/M<=Fr(1,M) for n in (1,2,9) for M in (50,400)))
G=json.load(open(os.path.join(H,"realism.json"))); live=realism.cells("communities")
ck("realistic cells reproduced (communities)",all(abs(a["min"]["cov"]-b["min"]["cov"])<1e-9 for a,b in zip(live,[r for r in G if r["data"]=="communities"])))
for t in ("min","lo"):
    ok=[r for r in G if r[t]["cov"]>=1-r["alpha"]]; ln=sorted(r[t]["length_ratio"] for r in ok); fails=[r for r in G if r not in ok]
    ck("realistic counts as claimed (%s)"%t,len(G)==30 and len(ok)==25 and {r["data"] for r in fails}=={"wine"},"covered %d/30, lowest wine coverage at 90%% target %.3f, length x%.1f-%.1f median %.1f"%(len(ok),min(r[t]["cov"] for r in fails if r["alpha"]==.1),ln[0],ln[-1],ln[len(ln)//2]))
ck("claim.md at most 250 words",len(open(os.path.join(H,"claim.md"),encoding="utf-8").read().split())<=250)
sys.exit(bool(bad))
