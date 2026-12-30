"""Re-checks the claims. NumPy only. Exit code 1 on any failure. States are bitmasks."""
import sys, random, itertools, time
from fractions import Fraction as F
import numpy as np
P=2147483629; random.seed(20261222); t0=time.time(); FAIL=[]
def ok(name,c,info=''):
    print(('PASS ' if c else 'FAIL ')+name,info,'[%.0fs]'%(time.time()-t0),flush=True)
    if not c: FAIL.append(name)
def rank(A):                                   # exact rank modulo a large prime
    if not A or not A[0]: return 0
    A=np.array([[int(x)%P for x in r] for r in A],dtype=object); r=0
    for c in range(A.shape[1]):
        p=next((i for i in range(r,len(A)) if A[i,c]),None)
        if p is None: continue
        A[[r,p]]=A[[p,r]]; A[r]=A[r]*pow(int(A[r,c]),-1,P)%P
        for i in range(r+1,len(A)):
            if A[i,c]: A[i]=(A[i]-A[i,c]*A[r])%P
        r+=1
        if r==len(A): break
    return r
def crit(n,K,pi):                              # rows: non-states next to a state; columns x_0.., y_0..
    d=dict(zip(K,pi)); rows={}
    for k in K:
        for q in range(n):
            s=k^(1<<q)
            if s not in d: rows.setdefault(s,[0]*(2*n))[q if k>>q&1 else n+q]=d[k]
    return list(rows.values())
def nul(n,K,pi,U=None):
    U=list(range(n)) if U is None else U
    return 2*len(U)-rank([[r[q] for q in U]+[r[n+q] for q in U] for r in crit(n,K,pi)])
def norm(pi): i=pow(sum(pi)%P,-1,P); return [x*i%P for x in pi]
def rnd(k): return [random.randrange(1,P) for _ in range(k)]
def jacnul(n,K,pi,b,e):                        # direct Jacobian of P(R) in (beta, eta, pi with sum 1)
    pi=norm(pi); J=[]
    def lk(R,k,skip=-1):
        v=1
        for q in range(n):
            if q!=skip: v=v*(((1-b[q]) if R>>q&1 else b[q]) if k>>q&1 else (e[q] if R>>q&1 else 1-e[q]))%P
        return v
    for R in range(1<<n):
        L=[lk(R,k) for k in K]; s=[1 if R>>q&1 else -1 for q in range(n)]
        J.append([-s[q]*sum(p*lk(R,k,q) for k,p in zip(K,pi) if k>>q&1) for q in range(n)]
                +[ s[q]*sum(p*lk(R,k,q) for k,p in zip(K,pi) if not k>>q&1) for q in range(n)]
                +[l-L[-1] for l in L[:-1]])
    return len(J[0])-rank(J)
def copies(n,K,m):
    pos=[];c=0
    for q in range(n): pos.append(((1<<m[q])-1)<<c); c+=m[q]
    return c,[sum(pos[q] for q in range(n) if k>>q&1) for k in K]
def graded(n,K):
    S=set(K); return [q for q in range(n) if all(k|1<<q in S for k in K)],[q for q in range(n) if all(k&~(1<<q) in S for k in K)]
def indep(n,K,pi,q):                           # is mastery of q independent of all other items?
    d=dict(zip(K,pi)); L={k&~(1<<q) for k in K}; v=[(d.get(l,0),d.get(l|1<<q,0)) for l in L]
    return all((v[0][0]*w[1]-v[0][1]*w[0])%P==0 for w in v)
def structs(n):
    full=(1<<n)-1
    for m in range(1<<(full-1)): yield [0]+[s for s in range(1,full) if m>>(s-1)&1]+[full]
def learning(n,K):
    S=set(K); return all(k==0 or any(k>>q&1 and k^(1<<q) in S for q in range(n)) for k in K) and all(a|b in S for a in K for b in K)

# A. small criterion matrix has the same nullity as the full Jacobian
bad=N=0
def A(n,K,pi):
    global bad,N; N+=1; bad+= nul(n,K,pi)!=jacnul(n,K,pi,rnd(n),rnd(n))
for n in (1,2):
    for m in range(1,1<<(1<<n)): A(n,[k for k in range(1<<n) if m>>k&1],rnd(bin(m).count('1')))
for K in structs(3): A(3,K,rnd(len(K))); A(3,K,[random.randrange(1,3) for _ in K])
for _ in range(100):
    K=[k for k in range(16) if random.random()<random.choice([.2,.4,.7])] or [0]; A(4,K,rnd(len(K))); A(4,K,[random.randrange(1,3) for _ in K])
ok('A criterion = Jacobian nullity',bad==0,'%d cases'%N)

# B. nullity formula with copies, including independent and tied points
bad=N=hit=0
def B(n,K,m,pi):
    global bad,N,hit; c,K2=copies(n,K,m); f=2*sum(m[q]==2 and indep(n,K,pi,q) for q in range(n))+nul(n,K,pi,[q for q in range(n) if m[q]==1])
    j=jacnul(c,K2,pi,rnd(c),rnd(c)); N+=1; bad+=f!=j; hit+=any(m[q]==2 and indep(n,K,pi,q) for q in range(n))
for m in (1,2,3): B(1,[0,1],[m],rnd(2))
for K in structs(2):
    for m in itertools.product((1,2,3),repeat=2):
        B(2,K,m,rnd(len(K))); B(2,K,m,[1]*len(K))
allK=list(structs(3))
for K in random.sample(allK,14)+[list(range(8))]:
    B(3,K,random.choice([(2,2,1),(1,2,2),(2,1,1),(1,1,2),(2,2,2)]),random.choice([rnd(len(K)),[1]*len(K)]))
ok('B nullity formula for copies',bad==0 and hit>5,'%d cases, %d with an independent twinned item'%(N,hit))

# C. explicit pairs of different parameters with the same response probabilities, exact fractions
def law(n,K,pi,b,e):
    out=[]
    for R in range(1<<n):
        t=F(0)
        for k,p in zip(K,pi):
            for q in range(n): p=p*(((1-b[q]) if R>>q&1 else b[q]) if k>>q&1 else (e[q] if R>>q&1 else 1-e[q]))
            t+=p
        out.append(t)
    return out
def move(n,K,pi,b,e,x,y):                      # apply the flows x (1->0), y (0->1) and return new parameters
    d={k:p for k,p in zip(K,pi)}
    for q in range(n):
        w={}
        for k,p in d.items():
            on=k>>q&1; f=x[q] if on else y[q]
            w[k]=w.get(k,0)+p*(1-f); w[k^(1<<q)]=w.get(k^(1<<q),0)+p*f
        d=w
    assert all(v==0 for k,v in d.items() if k not in set(K))
    b2=[];e2=[]
    for q in range(n):                         # M' = M A^-1, columns (not mastered, mastered)
        D=1-x[q]-y[q]; e2.append((e[q]*(1-x[q])-(1-b[q])*y[q])/D); c=(-e[q]*x[q]+(1-b[q])*(1-y[q]))/D; b2.append(1-c)
    return [d[k] for k in K],b2,e2
def pair(name,n,K,pi,x,y):
    b=[F(1,10)]*n; e=[F(3,20)]*n; p2,b2,e2=move(n,K,pi,b,e,x,y)
    good=law(n,K,pi,b,e)==law(n,K,p2,b2,e2) and (b2,e2)!=(b,e) and min(p2)>0 and all(0<u<1 and 0<v<1 and u+v<1 for u,v in zip(b2,e2))
    ok(name,good,'beta '+str([str(v) for v in b2])+' eta '+str([str(v) for v in e2]))
# order: a a' b c x x' ; x needs b or c, both need a
n,K=copies(4,[0,1,3,5,7,11,13,15],[2,1,1,2]); pi=[F(1,8)]*8; x=F(1,20)
pair('C1 learning space with twins for its graded items',n,K,pi,[0,0,x,-x/(1+x),0,0],[0]*6)
n,K=copies(2,[0,1,2,3],[2,2]); x=F(10,181); y=F(-9,181)   # solves y(1-y)+x(1-x)=0
pair('C2 twins with equal error rates, independent mastery',n,K,[F(1,4)]*4,[x,x,0,0],[y,y,0,0])
n,K=copies(1,[0,1],[2]); pair('C3 a single item and its twin',n,K,[F(1,2)]*2,[x,x],[y,y])

# D. exhaustive small structures
c={}
for n in (2,3,4):
    free=tot=ls=lsbad=rulebad=0
    for K in structs(n):
        fg,bg=graded(n,K); tot+=1; free+=bool(set(fg)&set(bg))
        if learning(n,K):
            ls+=1; pi=rnd(len(K)); U=[q for q in range(n) if q not in fg and q not in bg]; lsbad+=nul(n,K,pi,U)>0
            U2=[q for q in U if any(v!=q and all(k>>q&1 for k in K if k>>v&1) for v in range(n))]; rulebad+=nul(n,K,pi,U2)>0
    c[n]=(tot,free,ls,lsbad,rulebad)
ok('D counts (structures, with a free item, learning spaces, graded twins fail, rule fails)',c=={2:(4,1,3,0,0),3:(64,10,22,0,0),4:(16384,235,485,12,0)},str(c))
# E. standard errors at N=1000, two twinned items, all four states, mastery 1/2, beta .10, eta .15
def se(m,rho,b=.1,e=.15,h=1e-6):
    n=sum(m); own=[q for q in range(2) for _ in range(m[q])]; K=[(0,0),(1,0),(0,1),(1,1)]
    th=np.r_[np.full(n,b),np.full(n,e),(1+rho)/4,(1-rho)/4,(1-rho)/4]; R=np.array(list(itertools.product((0,1),repeat=n)))
    def law(t):
        o=0
        for k,w in zip(K,np.r_[t[2*n:],1-t[2*n:].sum()]):
            c=np.array([1-t[i] if k[own[i]] else t[n+i] for i in range(n)]); o=o+w*np.prod(np.where(R,c,1-c),axis=1)
        return o
    J=np.array([(law(th+h*d)-law(th-h*d))/(2*h) for d in np.eye(len(th))]).T
    return np.sqrt(np.linalg.inv((J/law(th)[:,None]).T@J)[0,0]/1000)
v=[round(float(z),3) for z in (se([2,2],.5),se([2,2],.1),se([3,3],0.))]
ok('E SE(beta): twins corr .5, twins corr .1, triples corr 0',v==[.028,.134,.018],str(v))
print('failures:',FAIL); sys.exit(bool(FAIL))
