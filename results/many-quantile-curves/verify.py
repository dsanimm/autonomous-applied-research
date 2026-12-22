"""python -B verify.py   (about a minute, pure Python + scipy for one LP check). Exits nonzero on failure."""
import random,sys,os,csv,math,time
from collections import Counter
from qpath import *
random.seed(11);T0=time.time()
def need(c,m):
    if not c: print('FAIL',m); sys.exit(1)
def brute(data,t,D):
    """independent dynamic programme over all response values; smallest optimal fit"""
    vals=sorted({y for d in data for y,_ in d}); F=[]; prev=[0]*len(vals)
    for d in data:
        row=[prev[j]+sum(w*(t*(y-v) if y>=v else (D-t)*(v-y)) for y,w in d) for j,v in enumerate(vals)]
        F.append(row); prev=[]; b=None
        for x in row: b=x if b is None or x<b else b; prev.append(b)
    out=[]; j=len(vals)-1
    for r in reversed(F): r=r[:j+1]; j=r.index(min(r)); out.append(vals[j])
    return out[::-1]
def size(st): return sum(s['items']+s['act'] for s in st)
def bound(data,lv,st):
    N=sum(map(len,data)); H=int(math.log2(len(lv)))+1
    need(size(st)<=10*N*H*H,'size bound'); return size(st)/(10*N*H*H)
worst=0
for T in range(5000):
    n=random.randint(1,9);R=random.choice([1,2,4,20]);D=random.choice([2,3,5,12,37])
    data=[[(random.randint(0,R)+random.choice([0,0,i]),random.randint(1,random.choice([1,4]))) for _ in range(random.randint(1,random.choice([1,3])))] for i in range(n)]
    lv=sorted(random.sample(range(1,D),random.randint(1,D-1)));st=[]
    M=fill(all_curves(data,lv,D,st),len(lv),n);worst=max(worst,bound(data,lv,st))
    for k,t in enumerate(lv): need(M[k]==brute(data,t,D),(data,t,D))
print('5000 small cases (ties, weights, repeated x, N=1, K=1 included) equal exhaustive DP; size/bound max %.2f'%worst)
for K in (1,2,31,255):
    for kind in range(5):
        n=600;y=[[random.random(),i/n*3+random.gauss(0,1),-i,i/n*25+random.gauss(0,1),random.randint(0,9)][kind] for i in range(n)]
        data=[[(v,1)] for v in y];st=[];M=fill(all_curves(data,range(1,K+1),K+1,st),K,n);bound(data,range(1,K+1),st)
        for k in range(0,K,max(1,K//12)): need(M[k]==direct(data,k+1,K+1),'direct')
print('structured cases equal separate fits; size bound holds')
n=1023;K=1022;data=[[(-i,1)] for i in range(n)];st=[];M=fill(all_curves(data,range(1,K+1),K+1,st),K,n)
need(all(len(set(r))==1 for r in M) and len({r[0] for r in M})==K,'decreasing example')
print('decreasing responses, n=1023, K=1022: no coordinate ever repeats, freezing visits %d, shared recursion %d'%(n*K,size(st)))
here=os.path.dirname(os.path.abspath(__file__));c=Counter()
for p in 'numpy pandas sklearn matplotlib sympy statsmodels'.split():
    for r in csv.reader(open(os.path.join(here,'files_%s.csv'%p))): c[int(r[0]),int(r[1])]+=1
g={}
for (x,y),w in sorted(c.items()): g.setdefault(x,[]).append((y,w))
data=[g[x] for x in sorted(g)];N=len(c)
for K in (31,999):
    st=[];M=fill(all_curves(data,range(1,K+1),K+1,st),K,len(data));bound(data,range(1,K+1),st)
    for k in range(0,K,max(1,K//31)): need(M[k]==direct(data,k+1,K+1),'files')
    fr=0;S=[(-1,K)]; cnt=[len(d) for d in data]
    while S:
        a,b=S.pop();m=(a+b)//2;fr+=N if a<0 or b>=K else sum(w for w,u,v in zip(cnt,M[a],M[b]) if u!=v)
        if m-a>1:S.append((a,m))
        if b-m>1:S.append((m,b))
    print('held-out files N=%d K=%d: separate %d, freeze-only %d, shared items+active %d'%(N,K,K*N,fr,size(st)))
    need(size(st)*(2.0 if K==31 else 20)<K*N,'file work')
# LP objective on one package
import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
obs=[(i,y,w) for i,d in enumerate(data[::12]) for y,w in d];n=len(data[::12]);m=len(obs)
A=sp.csr_matrix((np.ones(m),(range(m),[o[0] for o in obs])),(m,n));I=sp.eye(m);w=np.array([o[2] for o in obs],float);y=np.array([o[1] for o in obs],float)
G=sp.hstack([sp.eye(n-1,n)-sp.eye(n-1,n,k=1),sp.csr_matrix((n-1,2*m))])
for t in (1,8,16,31):
    r=linprog(np.r_[np.zeros(n),w*t/32,w*(32-t)/32],A_ub=G,b_ub=np.zeros(n-1),A_eq=sp.hstack([A,I,-I]),b_eq=y,bounds=[(None,None)]*n+[(0,None)]*(2*m),method='highs')
    q=np.array(direct(data[::12],t,32),float);e=y-A@q;o=float((w*np.where(e>0,t*e,(t-32)*e)/32).sum());need(r.status==0 and abs(o-r.fun)<=1e-7*max(1,o),('LP',o,r.fun))
print('HiGHS optimal values match (%d obs, 4 levels)'%m);print('OK %.0fs'%(time.time()-T0))
