"""Checks for paper.tex.  Exit 0 = all pass, 1 = failure.   python -B verify.py            (about a minute)
python -B verify.py --plant a   alters Theorem 1 (claims a rule for 4 states and 7 seats);   must exit 1
python -B verify.py --plant b   alters Theorem 2 (claims a rule for 4 states and 15 seats, one seat each); must exit 1
python -B verify.py --effect    prints the frequencies quoted in Section 7
Sections 1-3 work in exact integers or fractions; section 4 uses a floating-point LP as an independent cross-check."""
import os,sys
for v in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[v]="1"
import itertools,random
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog

# ---------------- the statement under test
MAX0={4:6,5:4,6:3}                       # Theorem 1: largest house with a rule; 2 for n>=7
MAXS={4:10,5:6,6:5,7:4,8:4,9:4}          # Theorem 2: largest spare h-n with a rule; 3 for n>=10
MINS={4:11,5:9,6:6,7:5,8:5,9:5}          # Theorem 2: smallest spare from which no rule exists; 4 for n>=10
NMAX=12
if '--plant' in sys.argv:
    w=sys.argv[sys.argv.index('--plant')+1]
    if w=='a':MAX0[4]=7
    elif w=='b':MAXS[4]=11;MINS[4]=12
    else:sys.exit('unknown plant')
bad=[]
def ok(c,m):
    print(('pass  ' if c else 'FAIL  ')+m,flush=True)
    if not c:bad.append(m)

# ---------------- rules: thresholds d(m),d(m+1),...   m=0 (Theorem 1) or m=1 (every state starts with one seat)
T0={(4,1):[1],(4,3):[1,3,7],(4,4):[2,5,10,20],(4,5):[4,9,17,26,49],(4,6):[9,20,36,54,80,140],
    (5,3):[2,7,17],(5,4):[1,3,6,13],(6,3):[1,4,11]}
T1={(4,8):[3,5,7,13],(4,9):[3,5,7,9,16],(4,10):[7,11,15,20,26,45],(4,11):[6,9,13,17,21,26,45],(4,12):[12,18,25,33,41,50,60,104],
    (4,13):[17,26,35,46,58,69,81,97,167],(4,14):[114,173,231,305,382,458,534,615,723,1249],
    (5,9):[4,7,10,17],(5,10):[7,11,16,22,40],(5,11):[4,6,9,12,15,28],(6,10):[4,7,10,18],(6,11):[5,8,12,16,30],
    (7,11):[7,12,18,33],(8,12):[8,14,21,38],(9,13):[14,25,37,69]}
def table(n,h,m):
    if m==0:return [1] if h==1 else [1,n] if h==2 else T0.get((n,h))
    return [1] if h==n+1 else [1,2] if h==n+2 else [n,2*n-1,3*n] if h==n+3 else T1.get((n,h))
# tie orders, highest first, as (state, seats already held); labels not listed come last
ORD={(4,6,0):[(1,0),(2,0),(4,3),(3,0),(1,3),(2,3),(3,3),(4,0)],
     (5,11,1):[(j,6) for j in range(1,6)]+[(1,1),(2,1),(4,4),(5,4),(3,1),(1,4),(2,4),(3,4),(4,1),(5,1)],
     (6,11,1):[(j,5) for j in range(1,7)]+[(1,1),(2,1),(4,3),(5,3),(6,3),(3,1),(1,3),(2,3),(3,3),(4,1),(5,1),(6,1)]}
def parts(t,k,lo,mx=None):
    mx=t if mx is None else mx
    if k==0:
        if t==0:yield ()
        return
    for x in range(min(t-lo*(k-1),mx),lo-1,-1):
        for r in parts(t-x,k-1,lo,x):yield (x,)+r
def margins(n,h,m,d):
    """inequalities (U) and (L) of Lemma 7: yields (kind,b or a,c,slack); slack>0 is strict"""
    D=lambda a:d[a-m]
    for b in range(max(2,m+1),h-m*(n-1)+1):
        for c in parts(h-b,n-1,m):yield 'U',b,c,(h-b+1)*D(b-1)-(b-1)*sum(D(x) if x-m<len(d) else 10**9 for x in c)
    for a in range(m,h-m*(n-1)):
        for c in parts(h-a,n-1,m):
            if any(x>m for x in c):yield 'L',a,c,(a+1)*sum(D(x-1) for x in c if x>m)-(h-(c.count(1) if m else 0)-a-1)*D(a)
def seats(p,h,d,m,order):
    """priority rule in exact arithmetic with a strict label order"""
    n=len(p);a=[m]*n;rank={(i-1,l):-k for k,(i,l) in enumerate(order)} if order else None
    for _ in range(h-m*n):
        best=None
        for i in range(n):
            if a[i]-m>=len(d):continue
            lab=rank.get((i,a[i]),-1000-10*a[i]-i) if rank is not None else -(100*a[i]+i)   # default: fewer seats held wins
            k=(F(p[i],d[a[i]-m]),lab)
            if best is None or k>best[0]:best=(k,i)
        a[best[1]]+=1
    return a
def quota_ok(p,a,h):
    P=sum(p);return all(abs(x*P-h*q)<P for x,q in zip(a,p))
def rule_ok(n,h,m):
    """True if the printed rule provably satisfies quota (strict inequalities, or ties settled by the label order)"""
    d=table(n,h,m)
    if d is None:return False
    if not all(x<y for x,y in zip(d,d[1:])):return False
    for k,b,c,s in margins(n,h,m,d):
        if s<0:return False
        if s==0:
            if k=='L' and m==0 and 0 in c:continue      # equality would need a state of population 0
            if k=='U':pr=[d[b-1-m]]+[d[x-m] for x in c]
            else:
                z=c.count(1) if m else 0;S=d[b-m]+sum(d[x-1-m] for x in c if x>m)
                pr=[F(d[b-m])]+[F(d[x-1-m]) if x>m else F(S,h-z) for x in c]
                L=1
                for x in pr:L=L*F(x).denominator
                pr=[int(x*L) for x in pr]
            for q in set(itertools.permutations(pr)):
                if not quota_ok(q,seats(q,h,d,m,ORD.get((n,h,m))),h):return False
    return True
def paradox(P,A):
    P=np.array(P);A=np.array(A)
    return any((((P>=P[i])&(A<A[i])).any(1)&((P<=P[i])&(A>A[i])).any(1)).any() for i in range(len(P)))
def brute(n,h,m,N,top):
    R=random.Random(100*n+h);P=[tuple(R.randint(1,top) for _ in range(n)) for _ in range(N)]
    A=[seats(p,h,table(n,h,m),m,ORD.get((n,h,m))) for p in P]
    return all(quota_ok(p,a,h) for p,a in zip(P,A) if m==0 or min(p)*h>=sum(p)) and not paradox(P,A)

# ---------------- exhaustive refutation of a finite family of profiles (no SAT solver)
def no_rule(P,h):
    n=len(P[0])
    def opts(p):
        S=sum(p);f=[h*x//S for x in p];R=[i for i in range(n) if h*p[i]%S]
        return [tuple(f[i]+(i in c) for i in range(n)) for c in itertools.combinations(R,h-sum(f))]
    def clash(p,a,q,b):
        for p,a,q,b in((p,a,q,b),(q,b,p,a)):
            if any(q[i]>=p[i] and b[i]<a[i] for i in range(n)) and any(q[j]<=p[j] and b[j]>a[j] for j in range(n)):return True
        return False
    O=[opts(p) for p in P];K=len(P);N={}
    for x in range(K):
        for a in O[x]:N[x,a]=[{b for b in O[y] if y==x or not clash(P[x],a,P[y],b)} for y in range(K)]
    def prop(dom,queue):
        while queue:
            y=queue.pop()
            for x in range(K):
                if x!=y:
                    k=[a for a in dom[x] if N[x,a][y]&dom[y]]
                    if len(k)<len(dom[x]):
                        if not k:return None
                        dom[x]=set(k);queue.add(x)
        return dom
    def rec(dom):
        x=min((x for x in range(K) if len(dom[x])>1),key=lambda x:len(dom[x]),default=None)
        if x is None:return False
        for a in sorted(dom[x]):
            d=[set(s) for s in dom];d[x]={a};d=prop(d,{x})
            if d is not None and not rec(d):return False
        return True
    d=prop([set(o) for o in O],set(range(K)))
    return d is None or rec(d)
def family0(n,h):
    """profiles of Theorem 1(b); None when (h-2)(n-4)<=2"""
    g=(h-2)*(n-4)-2
    if g<=0:return None
    s=-(-(h-1)*(n-3)//g);v=(h-2)*(n-2)
    A=[tuple(s*x for x in [v]+[n-2 if j==k else 1 for j in range(2,n+1)]) for k in range(2,n+1)]
    B=[tuple([s*v]+[s if j in kl else 1 for j in range(2,n+1)]) for kl in itertools.combinations(range(2,n+1),2)]
    return A+B
def family1(n,h):
    """profiles of Theorem 2(b); None when s(n-4)<3(n-2), s=h-n"""
    H=h-n
    if H<2 or H*(n-4)<3*(n-2):return None
    v=(H-1)*(n-2);z=v+2*(n-1);s=H+3
    A=[tuple([s*v]+[s*(2*(n-2) if j==k else n-1) for j in range(2,n+1)]) for k in range(2,n+1)]
    B=[tuple([s*v]+[s*(n-1) if j in kl else z for j in range(2,n+1)]) for kl in itertools.combinations(range(2,n+1),2)]
    assert all(h*min(p)>=sum(p) for p in A+B)
    return A+B

# ---------------- four states: the chains of inequalities in Sections 4 and 5
def chain0(h):
    """True if the integer inequalities (1)-(7) with u=h+29 contradict each other, in exact arithmetic"""
    u=h+29
    # positivity of D(0)-1, then the averaged inequality (7h-36)u+(2h-24)X<=28h-90 for 1<=X<=u
    return h>6 and (h-6)*u>7*h-18 and min((7*h-36)*u+(2*h-24)*X for X in(1,u))>28*h-90
def chain0_algebra():
    """re-derives the averaged inequality from rows 1,2,3,6,7 at random rational points: it must be an exact combination"""
    R=random.Random(5)
    for _ in range(300):
        h=R.randint(7,80);u,X,Y,Z,T,W=[F(R.randint(1,999),R.randint(1,9)) for _ in range(6)]
        r1=(h-2)*(u+2*X)-2*(W-1);r2=3*W-(h-3)*(u+2*(Y-1));r3=(h-3)*(u+X+Y)-3*(T-1)
        r6=4*T-(h-4)*(u+X-1+Z-1);r7=(h-3)*Z-3*(u+X-1+T-1)
        tt=((h-3)*r6+(h-4)*r7)/h                      # T-(h-4)(u+X-2)
        if tt!=T-(h-4)*(u+X-2):return False
        total=3*r1+2*r2+4*(r3+3*tt)                   # nonnegative combination
        if total!=28*h-90-(7*h-36)*u-(2*h-24)*X:return False
    return True
def total_bound(h):
    """largest total of a profile built in Section 4, u=h+29"""
    u=h+29;W=1+F(3*(h-2)*u,2);Y=3*W/(h-3)-u+1;S=2*u+Y;T=1+(h-3)*S/3
    return max(F(3*h*u,2)+1,W+max(F(u+2),3*W/(h-3)+1),h*S/3+1,T+max(F(u+2),4*T/(h-4)+1),F(h,h-2)*(u+T+Y),F(h,h-3)*(2*u+T))
def chain1(h):
    """True if the limit inequalities of Section 5 and their side conditions give a contradiction"""
    side=[3*(h-5)<5*(h-6),18*(h-5)<=20*(h-6),5*(h-6)<6*(h-7),12+5*(h-6)<6*(h-4),24+5*(h-6)<6*(h-3),3*(h-6)<4*(h-7),
          4*(h-6)<5*(h-7),3*(h-6)<5*(h-7),3*(h-9)>=2*(h-6)]
    gap=lambda X:5*(h-6)+10*(h-8)*(1+X)-6*(h-5)*(1+2*X)
    return all(side) and gap(0)>0 and gap(1)>0
def lp4(h,zero,cap):
    """independent of the chain, numerical check only: LP over all inequalities of Lemma 3 in the limit. True = infeasible.
    Also uses (L) with c_j=0 or c_k=0: that state then gets population 1 and is only asked for zero seats, so its term vanishes.
    zero: states whose lowest threshold has limit 0; cap: number of states with lowest threshold <= 1"""
    A=[];B=[];I=lambda j,a:j*h+a
    for i in range(3):
        j,k=[x for x in range(3) if x!=i]
        for b in range(2,h+1):
            for cj in range(h-b+1):
                ck=h-b-cj
                if(cj==0 and j in zero)or(ck==0 and k in zero):continue
                r=np.zeros(3*h);r[I(i,b-1)]-=h-b+1;r[I(j,cj)]+=b-1;r[I(k,ck)]+=b-1;A.append(r);B.append(1-b)
        for a in range(h-1):
            for cj in range(h-a):
                ck=h-a-1-cj;r=np.zeros(3*h);r[I(i,a)]+=h-a-1
                if cj:r[I(j,cj-1)]-=a+1
                if ck:r[I(k,ck-1)]-=a+1
                A.append(r);B.append(a+1)
            r=np.zeros(3*h);r[I(i,a)]=1;r[I(i,a+1)]=-1;A.append(r);B.append(0)
    bd=[(0,None)]*(3*h)
    for j in range(3):bd[I(j,0)]=(0,0) if j in zero else (0,1) if j<cap else (0,None)
    return linprog(np.zeros(3*h),A_ub=np.array(A),b_ub=B,bounds=bd,method='highs').status==2
FAM12=[(3,3,15,65),(3,5,25,65),(3,5,65,25),(3,15,65,3),(3,25,5,65),(3,25,65,5),(3,65,3,15),(3,65,5,25),(3,65,25,5),(5,3,25,65),(5,3,65,25),(5,5,11,65),(5,5,25,65),(5,5,65,11),(5,5,65,25),(5,11,5,65),(5,11,65,5),(5,25,3,65),(5,25,5,65),(5,25,65,3),(5,25,65,5),(5,65,3,25),(5,65,5,11),(5,65,5,25),(5,65,11,5),(5,65,25,3),(5,65,25,5),(11,5,5,65),(11,5,65,5),(11,11,11,65),(11,11,65,11),(11,65,5,5),(11,65,11,11),(15,3,3,65),(15,3,65,3),(15,65,3,3),(25,3,5,65),(25,3,65,5),(25,5,3,65),(25,5,5,65),(25,5,65,3),(25,5,65,5),(25,65,3,5),(25,65,5,3),(25,65,5,5),(65,3,5,25),(65,3,25,5),(65,5,3,25),(65,5,5,11),(65,5,5,25),(65,5,11,5),(65,5,25,3),(65,5,25,5),(65,11,5,5),(65,11,11,11),(65,25,3,5),(65,25,5,3),(65,25,5,5)]
FAM40=[(5,5,20,120),(5,10,20,120),(5,10,120,20),(5,20,10,120),(5,20,120,5),(5,20,120,10),(5,120,5,20),(5,120,10,20),(5,120,20,10),(10,5,20,120),(10,5,120,20),(10,10,10,120),(10,10,20,120),(10,10,120,10),(10,10,120,20),(10,20,5,120),(10,20,10,120),(10,20,120,5),(10,20,120,10),(10,120,5,20),(10,120,10,10),(10,120,10,20),(10,120,20,5),(10,120,20,10),(20,5,10,120),(20,5,120,5),(20,5,120,10),(20,10,5,120),(20,10,10,120),(20,10,120,5),(20,10,120,10),(20,120,5,5),(20,120,5,10),(20,120,10,5),(20,120,10,10),(120,5,5,20),(120,5,10,20),(120,5,20,10),(120,10,5,20),(120,10,10,10),(120,10,10,20),(120,10,20,5),(120,10,20,10),(120,20,5,10),(120,20,10,5),(120,20,10,10)]

def effect():
    rng=np.random.default_rng(1);N=400000
    def web(p,h):
        a=np.zeros(p.shape,int)
        for _ in range(h):a[np.arange(len(p)),(p/(2*a+1)).argmax(1)]+=1
        return a
    def ham(p,h):
        q=p*h;f=np.floor(q);r=q-f;k=(h-f.sum(1)).round().astype(int);o=np.argsort(np.argsort(-r,1),1);return (f+(o<k[:,None])).astype(int)
    for n,h in((4,6),(4,7),(4,10),(4,20),(5,5),(6,4),(7,3)):
        p=rng.exponential(size=(N,n));p/=p.sum(1,keepdims=True);g=np.exp(.05*rng.standard_normal((N,n)));p2=p*g
        w=(abs(web(p,h)-p*h)>=1).any(1).mean();a=ham(p,h);b=ham(p2/p2.sum(1,keepdims=True),h);x=np.zeros(N,bool);y=x.copy()
        for i in range(n):
            for j in range(n):
                t=(b[:,i]<a[:,i])&(b[:,j]>a[:,j]);x|=t&(g[:,i]>=1)&(g[:,j]<=1);y|=t&(g[:,i]>=g[:,j])
        print(f"n={n} h={h}: Webster breaks quota {100*w:.2f}%; Hamilton after 5% changes: paradox {100*x.mean():.2f}% (relative version {100*y.mean():.2f}%)")

def main():
    m0=lambda n:MAX0.get(n,2)
    hi=lambda n:MAXS.get(n,3)
    lo=lambda n:MINS.get(n,4)
    print('1. Rules')
    for n in range(4,NMAX+1):
        ok(all(rule_ok(n,h,0) for h in range(1,m0(n)+1)),f'Theorem 1: rule with quota for n={n}, h=1..{m0(n)}')
        ok(all(rule_ok(n,n+s,1) for s in range(1,hi(n)+1)),f'Theorem 2: rule with quota for n={n}, h-n=1..{hi(n)}')
    ok(all(brute(n,h,0,500,t) for n,h in((4,3),(4,5),(4,6),(5,4),(6,3),(7,2)) for t in(6,40) if table(n,h,0)),'random profiles: quota and no paradox, Theorem 1 rules')
    ok(all(brute(n,h,1,400,t) for n,h in T1 for t in(8,)),'random profiles: quota (shares >= 1) and no paradox, Theorem 2 rules')
    print('2. Impossibility, five or more states: exhaustive search on the explicit profiles')
    for n in range(5,9):
        H=range(m0(n)+1,m0(n)+(9 if n<8 else 4));ok(all(family0(n,h) and no_rule(family0(n,h),h) for h in H),f'Theorem 1, n={n}, h={H[0]}..{H[-1]}')
        H=range(n+lo(n),n+lo(n)+(7 if n<8 else 3));ok(all(family1(n,h) and no_rule(family1(n,h),h) for h in H),f'Theorem 2, n={n}, h={H[0]}..{H[-1]}')
    ok(all((family0(n,h) is not None)==(h>m0(n)) for n in range(5,60) for h in range(3,60)),'Theorem 1: the construction applies exactly above the stated limit, n,h<60')
    ok(all((family1(n,n+s) is not None)==(s>=lo(n)) for n in range(5,60) for s in range(1,60)),'Theorem 2: the construction applies exactly from the stated spare, n,h-n<60')
    print('3. Impossibility, four states')
    ok(all(chain0(h) for h in range(m0(4)+1,3000)) and not chain0(m0(4)),f'Theorem 1: inequalities contradict for h>={m0(4)+1} and not for h={m0(4)}')
    ok(chain0_algebra(),'Theorem 1: the final inequality is the stated combination of rows 1,2,3,6,7')
    ok(all(total_bound(h)<=3*h*(h+29) for h in range(7,3000)),'Theorem 1: profiles used have total at most 3h(h+29)')
    ok(all(chain1(h) for h in range(4+lo(4),5000)) and not chain1(3+lo(4)),f'Theorem 2: inequalities contradict for h>={4+lo(4)} and not for h={3+lo(4)}')
    print('4. Cross-checks that do not use the proofs for four states')
    Z=((),(0,),(0,1),(0,1,2))
    ok(all(lp4(h,z,3) for h in range(m0(4)+1,13) for z in Z) and not lp4(m0(4),(),3),f'LP over all inequalities: infeasible for h={m0(4)+1}..12, feasible at {m0(4)}')
    ok(no_rule(FAM12,12),f'exhaustive search: no rule on {len(FAM12)} profiles at h=12 (four states)')
    ok(all(40*min(p)>=sum(p) for p in FAM40) and no_rule(FAM40,40),f'exhaustive search: no rule on {len(FAM40)} profiles at h=40, every share at least 1 (four states)')
    print('ALL PASS' if not bad else f'{len(bad)} FAILED');return 1 if bad else 0
if __name__=="__main__":
    if '--effect' in sys.argv:effect();sys.exit(0)
    sys.exit(main())
