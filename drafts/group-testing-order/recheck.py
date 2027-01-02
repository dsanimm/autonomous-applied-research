"""Independent check of the corrected claim a (own code, nothing imported from run a). Exit 1 on failure.
V(D,B): least expected number of further tests GIVEN that D holds a defective (D empty: no information)."""
import random,sys,itertools
from fractions import Fraction as F
from functools import lru_cache
from math import sqrt
def need(ok,msg):
    print('ok  ' if ok else 'FAIL',msg,flush=True)
    if not ok: sys.exit(1)
def subsets(t):
    for r in range(1,len(t)+1): yield from itertools.combinations(t,r)
def nested(q):
    def good(s):
        x=F(1)
        for i in s: x*=q[i]
        return x
    good=lru_cache(None)(good)
    rest=lambda s,a:tuple(i for i in s if i not in a)
    add=lambda s,a:tuple(sorted(s+a))
    @lru_cache(None)
    def opts(D,B):
        out={}
        if D:
            for A in subsets(D):
                if len(A)==len(D): continue
                pos=(1-good(A))/(1-good(D)); C=rest(D,A)
                out[A]=1+pos*V(A,add(B,C))+(1-pos)*V(C,B)
        else:
            for A in subsets(B):
                C=rest(B,A); out[A]=1+good(A)*V((),C)+(1-good(A))*V(A,C)
        return out
    @lru_cache(None)
    def V(D,B):
        if len(D)==1: return V((),B)
        if not D and not B: return F(0)
        return min(opts(D,B).values())
    return V,opts
def rule(q):           # part 2: worst unit aside; best with second worst; leader = best
    q=sorted(q,reverse=True); z=q[-1]
    memo={}
    def T(i,j):
        if i>j: return 1
        if (i,j) not in memo:
            a=q[i]; b=q[j] if j>i else z
            memo[i,j]=(2-a*b+a*0+(1-a)*1) if j==i else 2-a*b+a*T(i+1,j-1)+(1-a)*T(i+1,j)
        return memo[i,j]
    return T(0,len(q)-2)
def rule_f(q):         # same, floating point, iterative
    q=sorted(q,reverse=True); z=q[-1]; m=len(q)-1
    prev2=[1.]*(m+2); prev=[3-q[i]-q[i]*z for i in range(m)]+[1.]
    for L in range(2,m+1):
        cur=[2-q[i]*q[i+L-1]+q[i]*prev2[i+1]+(1-q[i])*prev[i+1] for i in range(m-L+1)]
        prev2,prev=prev,cur+[1.]
    return prev[0]
def listcost(q,L):     # fixed list, survivor to the front
    @lru_cache(None)
    def t(held,k):     # held = surviving unit or -1, next list position k
        u=[] if held<0 else [held]
        while len(u)<2 and k<len(L): u.append(L[k]); k+=1
        if len(u)<2: return len(u)
        a,b=sorted(u,key=lambda i:-q[i])
        return 2-q[a]*q[b]+q[a]*t(-1,k)+(1-q[a])*t(b,k)
    return t(-1,0)
random.seed(77); R=lambda *a:F(random.randint(*a),10**5)
lo,hi=61804,70710
for wide in (0,1):
    for n,reps in ((2,25),(3,40),(4,30),(5,10),(6,3)):
        k=0
        while k<reps:
            q=[R(lo,hi) for _ in range(n)]
            if wide: q[0]=R(70711,85000); q[-1]=R(40000,hi)
            q.sort(reverse=True)
            if len(set(q))<n or not (q[0]*q[1]<F(1,2) and q[-2]*(1+q[-1])>1): continue
            k+=1; V,opts=nested(q); U=tuple(range(n)); o=opts((),U); m=min(o.values())
            best={A for A in o if o[A]==m}
            want={(0,1)} if n==2 else {(i,n-2) for i in range(n//2)}
            if best!=want or m!=rule(q): need(False,(q,best))
            for S in subsets(U):        # every state: pairs only, better unit tested first
                if len(S)<2: continue
                o=opts((),S); m=min(o.values())
                if any(len(A)!=2 for A in o if o[A]==m): need(False,('not a pair',q,S))
                for A in (A for A in o if o[A]==m):
                    o2=opts(A,tuple(i for i in S if i not in A))
                    if not o2[(A[0],)]<o2[(A[1],)]: need(False,('leader',q,S,A))
    need(True,'full nested optimum = rule, exact first pairs, pairs only, better unit leads; '+('wide' if wide else 'interval'))
lists={2:(0,1),3:(0,1,2),4:(0,2,1,3),5:(0,3,1,2,4),6:(0,4,1,3,2,5)}
for n,L in lists.items():
    for _ in range(40):
        q=sorted((F(x,10**5) for x in random.sample(range(lo,hi+1),n)),reverse=True)
        if listcost(q,L)!=rule(q): need(False,('list',q))
need(True,'a fixed list attains the optimum for N=2..6')
for n,reps in ((7,4),(8,1)):
    for _ in range(reps):
        q=sorted((F(x,10**5) for x in random.sample(range(lo,hi+1),n)),reverse=True); r=rule(q)
        if n==8: q=[float(x) for x in q]; r=rule_f(q)
        if min(listcost(q,L) for L in itertools.permutations(range(n)))<=r+(1e-12 if n==8 else 0): need(False,('list',n,q))
need(True,'no fixed list attains it: 4 cases N=7, 1 case N=8')
for name,q,pc in (('q=.62,.63,...,.68',[F(x,100) for x in range(62,69)],.004),('three p=.38, four p=.30',[F(62,100)]*3+[F(7,10)]*4,.03)):
    b=min(listcost(q,L) for L in itertools.permutations(range(7))); r=rule(q); g=100*float(b/r-1)
    print('  ',name,'best list',float(b),'rule',float(r),'excess %',round(g,4)); need(abs(g-pc)<(.0005 if pc<.01 else .002),'quoted excess over best list')
need(abs(rule_f([float(x) for x in q])-float(rule(q)))<1e-12,'floating-point rule')
g=[];a,b=(sqrt(5)-1)/2,sqrt(.5)
for n,reps in ((4,3000),(7,1500),(20,300),(100,40),(400,8)):
    s=0
    for _ in range(reps):
        q=sorted((random.uniform(a,b) for _ in range(n)),reverse=True); t=[0.]*(n+2); t[n-1]=1.
        for i in range(n-2,-1,-1): t[i]=2-q[i]*q[i+1]+q[i]*t[i+2]+(1-q[i])*t[i+1]
        s+=t[0]/rule_f(q)-1
    g.append(100*s/reps); print('   N',n,'mean excess of increasing-risk order %',round(g[-1],3))
need(all(.15<=x<.75 for x in g) and round(min(g),1)==.2 and round(max(g),1)==.7,'mean excess 0.2 to 0.7%')
print('ALL PASSED')
