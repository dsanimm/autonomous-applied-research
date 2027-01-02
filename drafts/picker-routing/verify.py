"""Re-checks the claim in about a minute. Exit code 0 only if every check passes."""
import os
for v in('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[v]='1'
import sys,numpy as np
from solver import *
import indep
rng=np.random.default_rng(2024);dps={R:DP(R) for R in(4,5)};ok=True
def check(name,c):
    global ok;ok&=bool(c);print('PASS' if c else 'FAIL',name,flush=True)
# 1. Theorem 1 and Corollary (penalty bound) on random instances
viol=pen=forced=tot=two=0
for it in range(70):
    R=4 if it%5 else 5;m=int(rng.integers(2,6 if R==4 else 5));N=500 if R==4 else 150
    L=[int(x) for x in rng.integers(2,12,R-1)] if it%3 else [int(rng.integers(2,12))]*(R-1)
    w=[int(rng.integers(2,13))]*(m-1) if it%2 else [int(x) for x in rng.integers(1,13,m-1)];I=[]
    while len(I)<N:
        q=rng.choice([.15,.4,.8],size=(m,R-1));P=[[[x for x in range(1,L[r]) if rng.random()<q[i,r]] for r in range(R-1)] for i in range(m)]
        d=(int(rng.integers(m)),int(rng.integers(R))) if rng.random()<.5 else None
        if all(any(P[i]) or(d and d[0]==i) for i in(0,m-1)):I.append((L,w,P,d))
    VC,W,dep=build(I);g=np.array([[[maxgap(L[r],P[i][r]) for r in range(R-1)] for i in range(m)] for _,_,P,_ in I])
    ww=np.array(w)[None,:,None];pr=np.maximum(g[:,:-1],g[:,1:])<ww;cell=np.zeros(g.shape,bool);cell[:,:-1]|=pr;cell[:,1:]|=pr;cell[:,:,[0,-1]]=False
    b=dps[R].solve(VC,W,dep);viol+=(dps[R].solve(nodouble(VC,cell),W,dep)!=b).sum();c=dps[R].solve(nodouble(VC),W,dep)
    k=b%BIG;forced+=(k>0).sum();tot+=N;two+=((k>0).sum() if m==2 else 0)
    pen+=((c-b+k)//BIG>k*2*(max(w)-1)).sum()
print('random instances',tot,'needing a double',forced)
check('Theorem 1: doubles needed only where the gap condition holds',viol==0)
check('two aisles never need one',two==0);check('penalty bound',pen==0)
# 2. Theorem 2: S, forced double, penalty; nothing forced when w<=G and no double placed elsewhere
bad=0;n=[0,0]
def fam(A,L,B,Q,w,e,step):
    F=sorted(set(range(step,A,step)));return ([A,L,B],w,[[F,Q[0],[e]],[[A-e],Q[1],[]],[F,Q[2],[e]]],None)
for it in range(900):
    L=int(rng.integers(1,25));A,B=(L,L) if it%3 else (int(x) for x in rng.integers(3,30,2));e=int(rng.integers(1,3));step=int(rng.integers(1,4))
    if 2*e>min(A,B) or step>=A:continue
    Q=[[x for x in range(1,L) if rng.random()<rng.choice([0,.1,.3,.7,1])] for _ in range(3)];G=max(maxgap(L,q) for q in Q);w=G+int(rng.integers(1,12))
    I=fam(A,L,B,Q,w,e,step);h=maxgap(A,I[2][0][0]);mu=min(A-2*h-e,A-2*e,B-2*e)
    if mu<=G:continue
    VC,W,dep=build([I]);b=dps[4].solve(VC,W,dep)[0];c=dps[4].solve(nodouble(VC),W,dep)[0]//BIG;mid=np.ones((1,3,3),bool);mid[:,:,1]=False
    c2=dps[4].solve(nodouble(VC,mid),W,dep)[0]//BIG;S=4*w+2*A+4*L+6*e;n[0]+=1;n[1]+=mu>=w
    bad+=b//BIG!=S or b%BIG!=1 or c2<S+2*(min(w,mu)-G) or (mu>=w and c!=S+2*(w-G))
print('family members, with exact penalty',n);check('Theorem 2',bad==0 and n[0]>100 and n[1]>100)
# 2b. four blocks and dense picks against the integer program
bad=f=0
for it in range(5):
    L=[3]*4;w=3;P=[[sorted(int(x) for x in rng.choice([1,2],int(rng.integers(1,3)),replace=False)) for _ in L] for _ in range(3)];VC,W,dep=build([(L,w,P,(0,0))])
    b=dps[5].solve(VC,W,dep)[0];c=dps[5].solve(nodouble(VC),W,dep)[0]//BIG;E,p=indep.graph(L,w,P,(0,0));f+=b%BIG>0
    bad+=(indep.ilp(E,p,False)!=b//BIG)+(indep.ilp(E,p,True)!=c)
print('dense four-block instances 5, needing a double',f);check('four-block solver agrees with integer program',bad==0)
# 3. explicit instances
def gap(L,w,P,d=None):
    VC,W,dep=build([(L,w,P,d)]);return int(dps[4].solve(VC,W,dep)[0]//BIG),int(dps[4].solve(nodouble(VC),W,dep)[0]//BIG)
five=([13,10,13],15,[[[1],[],[1]],[[12],[],[]],[[1],[],[1]]]);eq=([10]*3,6,[[[1],[5],[1]],[[9],[5],[]],[[1],[5],[1]]])
for nm,(L,w,P) in(('five-point',five),('equal-block eight-point',eq)):
    a,c=gap(L,w,P);E,p=indep.graph(L,w,P,None);t=indep.tsp(E,p);i=indep.ilp(E,p,True);print(nm,'with',a,'without',c,'TSP',t,'ILP',i);check(nm,a==t and c==i and a<c)
# 4. independent solvers on random instances
x=indep.main(60);print('independent comparison',x);check('independent solvers agree',x[2]==0)
sys.exit(0 if ok else 1)
