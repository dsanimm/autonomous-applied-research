"""Checks for 'House-monotone quota in two-level hierarchies'. Needs NumPy and SciPy. About a minute, one thread.
Exit code 0 only if every check passes.  python -B verify.py            all checks, then planted errors that must be caught
                                         python -B verify.py --plant k   only the run with planted error k (1..4); must exit nonzero"""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import sys, time, random, itertools, subprocess
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
PLANT=int(sys.argv[2]) if "--plant" in sys.argv else 0
T0=time.time()
def need(c,msg):
    if not c: print("FAILED:",msg); sys.exit(1)
def say(*a): print("[%5.1fs]"%(time.time()-T0),*a,flush=True)
cei=lambda a,b:-(-a//b)

# ---------- statements under test ----------
FOUR=[(17,1),(64,1),(75,1),(160,1)];        FOUR_DIES=192
THREE=[(18088,38,1),(13000,5),(85,1)];      THREE_DIES=17266
TABLE_W=(158,548,1712,802); TABLE={"S1":1242,"S2":1210,"S3":1230,"S4":1353,"P12":1313,"P13":1293,"P14":1375,"P23":1325,"P24":1407,"P34":1387}
MEMBER_BOUND=F(3,2)                          # members stay below this, groups below 1
def delta(n): return (F((n+1)**2//4,n+1)-1)/n   # unavoidable excess over 1, n groups
if PLANT==1: FOUR=[(18,1),(64,1),(75,1),(160,1)]          # one entitlement changed by one unit
if PLANT==2: MEMBER_BOUND=F(1)                            # members claimed to stay within quota too
if PLANT==3: THREE_DIES=17265                             # wrong house size
if PLANT==4: delta=lambda n:(F((n+1)**2//4,n+1)-1)/n+F(1,50)  # lower bound claimed too strong

def dies(G):
    """first house size that no seat sequence within whole-house quota reaches (0: none up to the common denominator)"""
    w=[x for g in G for x in g]; gi=[i for i,g in enumerate(G) for _ in g]; W=[sum(g) for g in G]; D=sum(w); n=len(w); m=len(W); S={(0,)*n}
    for t in range(1,D+1):
        lo=[t*x//D for x in w]; hi=[cei(t*x,D) for x in w]; Lo=[t*x//D for x in W]; Hi=[cei(t*x,D) for x in W]; N=set()
        for a in S:
            d=[j for j in range(n) if a[j]<lo[j]]
            if len(d)>1: continue
            s=[0]*m
            for i,y in zip(gi,a): s[i]+=y
            for j in d or range(n):
                if a[j]<hi[j]:
                    s[gi[j]]+=1
                    if all(Lo[i]<=s[i]<=Hi[i] for i in range(m)): N.add(a[:j]+(a[j]+1,)+a[j+1:])
                    s[gi[j]]-=1
        S=N
        if not S: return t
    return 0

# 1 explicit failures
need(dies([(2,1),(1,1),(3,)])==0 and dies([(3,2),(4,1),(2,2,1)])==0,"controls that must succeed")
need(dies(FOUR)==FOUR_DIES,"four groups, denominator 320"); say("four groups of two members, denominator 320: no sequence reaches house size",FOUR_DIES)
if PLANT in(0,3): need(dies(THREE)==THREE_DIES,"three groups, denominator 31218"); say("three groups, seven members, denominator 31218: no sequence reaches",THREE_DIES)

# 2 ten-row table
D=sum(TABLE_W); need(D==3220,"table denominator")
for k,t in TABLE.items():
    f=[t*x//D for x in TABLE_W]; r=[t*x%D for x in TABLE_W]; I=[int(c)-1 for c in k[1:]]
    if k[0]=="S": need(sum(r)==2*D and all(r[j]<=t for j in range(4) if j not in I),"row "+k)
    else: need(sum(r)==D and all(r[j]>=t for j in I) and all(TABLE["S%d"%(j+1)]<=t for j in I),"row "+k)
say("ten-row table for denominator 3220 holds")

# 3 the 3/2 rule: groups by Tijdeman's rule, member with the earliest deadline inside the group
def group_seats(W,D,H):
    n=len(W); a=[0]*n; out=[]
    for t in range(1,H+1):
        el=[j for j in range(n) if n==1 or (2*n-2)*(W[j]*t-a[j]*D)>=D]
        j=min(el,key=lambda j:F((2*n-3)*D-(2*n-2)*(W[j]*t-a[j]*D),W[j]) if n>1 else 0); a[j]+=1; out.append(j)
    return out
def rule(G):
    D=sum(map(sum,G)); W=[sum(g) for g in G]; n=len(G); c=MEMBER_BOUND; a=[[0]*len(g) for g in G]; s=[0]*n; mg=mm=F(0)
    for t,i in enumerate(group_seats(W,D,D),1):
        g=G[i]; rel=[j for j in range(len(g)) if a[i][j]+1<F(t*g[j],D)+c]
        if not rel: return None
        j=min(rel,key=lambda j:(cei((a[i][j]+c)*D,g[j]),j)); a[i][j]+=1; s[i]+=1
        mg=max(mg,max(abs(F(s[k]*D-t*W[k],D)) for k in range(n))); mm=max(mm,max(abs(F(a[k][l]*D-t*G[k][l],D)) for k in range(n) for l in range(len(G[k]))))
    return mg,mm
rng=random.Random(5); top=F(0)
trees=[FOUR]+[[tuple(rng.randint(1,rng.choice((2,9,40))) for _ in range(rng.randint(1,6))) for _ in range(rng.randint(2,7))] for _ in range(260)]
for G in trees:
    r=rule(G); need(r is not None and r[0]<1 and r[1]<MEMBER_BOUND,f"rule outside its bounds on {G}: {r}"); top=max(top,r[1])
say("3/2 rule: %d trees, groups within quota, largest member deviation %.4f"%(len(trees),float(top)))
# Hall condition used in the proof, tested directly on the worst admissible slot sets is the inequality below
for _ in range(3000):
    c=F(rng.randint(2,6),2); w=F(rng.randint(1,30),rng.randint(31,60)); t1=rng.randint(1,40); t2=t1+rng.randint(1,60)
    cnt=sum(1 for k in range(1,120) if (k-c)/w//1+1>=t1+1 and -((-(k-1+c)/w)//1)<=t2)
    need(cnt<=max(0,(t2-t1)*w+2-2*c),"job count")
say("job-count inequality holds on 3000 random windows")

# 4 two groups: rounding rule with the same inside rule always stays in quota
for _ in range(400):
    A,B=[[rng.randint(1,rng.choice((3,30))) for _ in range(rng.randint(1,6))] for _ in range(2)]; G=(A,B); D=sum(A)+sum(B); a=[[0]*len(A),[0]*len(B)]; prev=0
    for t in range(1,D+1):
        s=cei(2*t*sum(A)-D,2*D); i=0 if s>prev else 1; need(s-prev in(0,1),"step"); prev=s
        rel=[j for j in range(len(G[i])) if a[i][j]*D<t*G[i][j]]; need(rel,"no released member")
        j=min(rel,key=lambda j:cei((a[i][j]+1)*D,G[i][j])); a[i][j]+=1
        need(all(t*x//D<=y<=cei(t*x,D) for g,b in zip(G,a) for x,y in zip(g,b)) and all(t*sum(g)//D<=sum(b)<=cei(t*sum(g),D) for g,b in zip(G,a)),"two-group quota")
say("two groups: 400 random trees within quota at every house size")

# 5 lower bound for n>=4 groups: at phase j/(n+1) every pattern of seated small members is contradicted at tolerance 1+delta(n)-slack
def clash(n,tol,D,seed):
    r=random.Random(seed); cut=sorted(r.sample(range(D//40,D-D//40),n-1)); W=[b-a for a,b in zip([0]+cut,cut+[D])]
    j=(n+1)//2; t0=D*j//(n+1); t=np.arange(t0,t0+D//400,dtype=np.int64); left=set(itertools.product((0,1),repeat=n))
    fr=np.array([(t*x%D)/D for x in W]); tau=t/D                                      # exact residues, then a float comparison with margin 1e-9
    for x in list(left):
        d=[x[i]-tau for i in range(n)]
        lo=sum(np.floor(fr[i]-tol+np.maximum(0,d[i])-1e-9)+1 for i in range(n))      # least group seats minus floor(tW_i)
        hi=sum(np.ceil(fr[i]+tol+np.minimum(0,d[i])+1e-9)-1 for i in range(n)); tot=np.rint(fr.sum(0))
        if ((lo>tot)|(hi<tot)).any(): left.discard(x)
    return left
for n,D,slack in((4,4*10**8,F(1,100)),(5,10**9,F(3,100))):
    tol=float(1+delta(n)-slack); need(D*D<2**62,"overflow"); left=clash(n,tol,D,n); need(not left,f"{n} groups: patterns {sorted(left)[:3]} survive at tolerance {tol}")
    say(f"{n} groups: all {2**n} patterns contradicted at deviation tolerance {tol:.3f}")
for n in range(4,60):
    j=(n+1)//2; V=min(max(F(k*(n+1-j),n+1),F((n-k)*j,n+1)) for k in range(n+1)); need(V==1+n*delta(n),"value of the counting bound")
say("counting bound equals ((n+1)^2//4)/(n+1) for n = 4..59")

# 6 three groups: linear program for the chain of inequalities (S slow, R, Q, P fast; each faster offset takes two values one apart)
def lp(err,gap,sign):   # err: slack in the two sums; gap: shortfall of a step from 1
    idx={}; 
    def v(k): return idx.setdefault(k,len(idx))
    rows=[]; rhs=[]
    def le(c,b): rows.append(c); rhs.append(b)
    for r in(0,1):
        for q in(0,1):
            for p in(0,1):
                g=[{v("S"):1,v(("P",r,q,p)):1},{v(("Q",r,q)):1},{v(("R",r)):1}]
                for A in itertools.product((0,1),repeat=3):
                    if any(A):
                        c={}
                        for a,h in zip(A,g):
                            if a:
                                for k,z in h.items(): c[k]=c.get(k,0)+z
                        le(c,1+err); le({k:-z for k,z in c.items()},1+err)
            le({v(("P",r,q,1)):-1,v(("P",r,q,0)):1},-1+gap)
        le({v(("Q",r,1)):-1,v(("Q",r,0)):1},-1+gap)
    le({v(("R",1)):-1,v(("R",0)):1},-1+gap)
    A=np.zeros((len(rows),len(idx)))
    for i,c in enumerate(rows):
        for k,z in c.items(): A[i,k]=z
    c=np.zeros(len(idx)); c[idx["S"]]=-sign
    o=linprog(c,A_ub=A,b_ub=rhs,bounds=[(-2,2) if k=="S" else (-1,1) for k in idx]); need(o.status==0,"linear program")
    return -o.fun
need(max(lp(0,0,1),lp(0,0,-1))<1e-7,"slow offset is not forced to zero")
e=1/200; up,dn=lp(9*e,3*e,1),lp(9*e,3*e,-1)
need(max(up,dn)<=88*e+1e-9 and up+dn<1-3*e,"slow offset has room for a full step")
say("three groups: slow offset forced to 0; with the proof's errors it has room %.3f, less than the step %.3f"%(up+dn,1-3*e))

if not PLANT:
    for k in(1,2,3,4):
        r=subprocess.run([sys.executable,"-B",os.path.abspath(__file__),"--plant",str(k)],capture_output=True,text=True); last=r.stdout.strip().splitlines()[-1]
        need(r.returncode!=0 and last.startswith("FAILED"),f"planted error {k} was not caught"); say(f"planted error {k} caught: {last[:110]}")
    print("ALL CHECKS PASSED")
