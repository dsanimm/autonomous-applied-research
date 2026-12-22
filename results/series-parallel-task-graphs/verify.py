"""Re-checks the core claims. Exits nonzero on failure. Run: python -B verify.py (standard library only)"""
import random, sys, time
from fractions import Fraction as F
from itertools import combinations
random.seed(7); t0=time.time()
def check(c,msg):
    if not c: print('FAIL',msg); sys.exit(1)
def interval_preds(iv): return [{j for j,J in enumerate(iv) if J[1]<=I[0]} for I in iv]
def length(n,pred,t):
    f=[None]*n
    def g(v):
        if f[v] is None: f[v]=t[v]+max((g(u) for u in pred[v]),default=0)
        return f[v]
    return max(g(v) for v in range(n))
def closure(n,E):
    p=[set() for _ in range(n)]
    for a,b in E: p[b].add(a)
    for b in range(n):               # edges go from lower to higher index
        for a in list(p[b]): p[b]|=p[a]
    return p
def nfree(n,p):
    c=lambda a,b:a in p[b] or b in p[a]
    for d in range(n):
        for a in p[d]:
            for b in p[d]:
                if a!=b and not c(a,b):
                    for x in range(n):
                        if x!=d and a in p[x] and not c(b,x) and not c(x,d): return False
    return True
# --- exact optimum by subset recursion (component -> max, connected -> best down-set cut)
def optimum(n,pred,t):
    P=[sum(1<<j for j in s) for s in pred]; Sx=[sum(1<<b for b in range(n) if P[b]>>a&1) for a in range(n)]; memo={}
    def bits(x):
        while x: l=x&-x; x^=l; yield l.bit_length()-1
    def comps(S):
        out=[]
        while S:
            c=fr=S&-S
            while fr:
                i=(fr&-fr).bit_length()-1; fr&=fr-1; nw=(P[i]|Sx[i])&S&~c; c|=nw; fr|=nw
            out.append(c); S&=~c
        return out
    def T(S):
        if S in memo: return memo[S]
        cs=comps(S)
        if len(cs)>1: r=max(map(T,cs))
        elif S&(S-1)==0: r=t[S.bit_length()-1]
        else:
            seen={0}; st=[0]; r=None
            while st:
                D=st.pop()
                for i in bits(S&~D):
                    if not P[i]&S&~D:
                        E=D|1<<i
                        if E!=S and E not in seen: seen.add(E); st.append(E)
            seen.discard(0)
            for D in seen:
                a=T(D)
                if r is None or a<r:
                    v=a+T(S&~D); r=v if r is None or v<r else r
        memo[S]=r; return r
    return T((1<<n)-1)
# 1. Theorem 3 for k=1..6, plus independent enumeration of all N-free supersets for k=3
for k in range(1,7):
    iv=[(0,i) for i in range(1,k+1)]+[(i,k+1) for i in range(1,k+1)]; t=[b-a for a,b in iv]; p=interval_preds(iv)
    check(length(2*k,p,t)==k+1 and optimum(2*k,p,t)==(2*k if k>1 else 2),f'half graph {k}')
def tc(n,R):
    R=set(R); ch=True
    while ch:
        new={(a,d) for a,b in R for c,d in R if b==c}-R; ch=bool(new); R|=new
    return frozenset(R)
base=tc(6,[(i,3+j) for i in range(3) for j in range(i,3)]); t=[1,2,3,3,2,1]; seen={base}; st=[base]; best=99; sp=0
while st:
    R=st.pop(); p=[{a for a,b in R if b==v} for v in range(6)]
    if nfree(6,p): sp+=1; best=min(best,length(6,p,t))
    for a in range(6):
        for b in range(6):
            if a!=b and (a,b) not in R and (b,a) not in R:
                S=tc(6,R|{(a,b)})
                if S not in seen: seen.add(S); st.append(S)
check(best==6,'six-task enumeration'); print(f'1 ok: half graphs k<=6; six tasks: {len(seen)} extensions, {sp} SP, shortest {best} vs 4  [{time.time()-t0:.1f}s]')
# 2. Theorem 1 construction, exact rationals
def dyadic(n,pred,t):
    s=[None]*n
    def g(v):
        if s[v] is None: s[v]=max((g(u)+t[u] for u in pred[v]),default=F(0))
        return s[v]
    T=max(g(v)+t[v] for v in range(n)); C=[]
    for v in range(n):
        h=F(T)
        while True:
            i=-((-s[v])//h)
            if (i+1)*h<=s[v]+t[v]: C.append((i*h,(i+1)*h)); break
            h/=2
        check(t[v]<4*h or h==T,'task longer than 4 cells')
    return T,[{u for u in range(n) if C[u][1]<=C[v][0]} for v in range(n)]
worst=0
for it in range(400):
    n=random.randint(1,16); q=random.choice((.05,.15,.3,.6))
    p=closure(n,[(a,b) for a in range(n) for b in range(a+1,n) if random.random()<q])
    t=[F(random.randint(1,9),random.randint(1,9))*random.choice((1,1,10,100)) for _ in range(n)]
    T,h=dyadic(n,p,t); L=length(n,h,t)
    check(all(p[v]<=h[v] for v in range(n)) and nfree(n,h) and L<4*T and T==length(n,p,t),'dyadic construction'); worst=max(worst,L/T)
for m in (8,16):
    iv=[(a,b) for a in range(m) for b in range(a+1,m+1)]; t=[F(b-a) for a,b in iv]; p=interval_preds(iv)
    T,h=dyadic(len(iv),p,t); L=length(len(iv),h,t); check(all(p[v]<=h[v] for v in range(len(iv))) and nfree(len(iv),h) and L<4*T,'all intervals'); worst=max(worst,L/T)
print(f'2 ok: factor-4 construction on 402 networks, worst ratio {float(worst):.3f}  [{time.time()-t0:.1f}s]')
# 3. Facts 1-5 and inequalities (1)-(4) of Theorem 2 on actual SP extensions
class Nd: pass
def build(S,iv,m,style):
    """random SP extension: S list of task ids; returns decomposition tree"""
    x=Nd(); x.S=frozenset(S); x.kids=(); x.kind='leaf'
    if len(S)==1: x.cost=iv[S[0]][1]-iv[S[0]][0]; return x
    left=set(S); comps=[]
    while left:
        st=[left.pop()]; c=list(st)
        while st:
            i=st.pop(); nb=[j for j in left if iv[j][1]<=iv[i][0] or iv[i][1]<=iv[j][0]]; left-=set(nb); st+=nb; c+=nb
        comps.append(c)
    if len(comps)>1:
        k=random.randint(1,len(comps)-1); random.shuffle(comps); x.kind='par'; A=sum(comps[:k],[]); B=sum(comps[k:],[])
    else:
        x.kind='ser'
        while True:
            if style==0 or random.random()<.1:
                A=set(random.sample(S,random.randint(1,max(1,len(S)//3)))); A|={j for i in A for j in S if iv[j][1]<=iv[i][0]}
            else:
                z=random.uniform(min(iv[i][0] for i in S),max(iv[i][1] for i in S)); w=random.random()
                A={i for i in S if iv[i][0]+w*(iv[i][1]-iv[i][0])<z}
                A|={j for i in A for j in S if iv[j][1]<=iv[i][0]}
            if 0<len(A)<len(S): break
        B=[i for i in S if i not in A]; A=list(A)
    x.kids=(build(list(A),iv,m,style),build(list(B),iv,m,style)); a,b=x.kids
    x.cost=a.cost+b.cost if x.kind=='ser' else max(a.cost,b.cost); return x
def test(a,b,m,style):
    Ls=(1,a,2*b,3*b); iv=[(s,s+l) for l in Ls for s in range(m-l+1)]; root=build(list(range(len(iv))),iv,m,style)
    vis=[]
    def walk(x,parent,before):    # before = units already placed before x along series ancestors
        x.u=[i for i in x.S if i<m]
        if x.u or (parent is not None and parent.kind=='ser' and parent.u):
            x.l=before; x.r=before+len(x.u); vis.append(x); check(sorted(x.u)==list(range(x.l,x.r)),'Fact 1')
        if x.u and x.kids:
            p,q=x.kids; walk(p,x,before); walk(q,x,before+(len(p.u) if x.kind=='ser' else 0))
        elif x.kids:
            for k in x.kids: k.u=[]
    walk(root,None,0)
    for x in vis: check(0<=x.l<=x.r<=m,'range')
    for s,e in iv: check(any(x.cost>=e-s and s<=x.l and x.r<=e for x in vis),'Fact 3')
    def level(c):
        big=[x for x in vis if x.cost>=c]; A=[x for x in big if not any(y.S<x.S for y in big)]
        A.sort(key=lambda x:order[id(x)]); return A
    order={}; ctr=[0]
    def pre(x):
        order[id(x)]=ctr[0]; ctr[0]+=1
        for k in x.kids: pre(k)
    pre(root)
    lev={}
    for c in (a,2*b,3*b):
        A=lev[c]=level(c); n=len(A); g=m-sum(x.r-x.l for x in A)
        check(n>=1 and A[0].r<=c and m-A[-1].l<=c and all(y.r-x.l<=c+1 and x.r<=y.l for x,y in zip(A,A[1:])),'Fact 4'); check(2*m-g<=(n+1)*(c+1),'Fact 4 sum')
    A3,A2=lev[3*b],lev[2*b]; th=F(a,a+1); K=root.cost; n,N=len(A3),len(A2)
    tot=0; cov=set()
    for X in A3:
        inn=[y for y in A2 if y.S<=X.S]; r=len(inn); g=(X.r-X.l)-sum(y.r-y.l for y in inn); cov|={id(y) for y in inn}; tot+=X.cost
        check(r>=1 and X.cost>=2*b*r+2*th*g-a*(r+1),'Fact 5 inside'); check(X.cost>=F(4,3)*b*(1+r)+F(2,3)*th*g-a*(r+1),'(1)')
    out=[y for y in A2 if id(y) not in cov]; q=len(out); G=m-sum(x.r-x.l for x in A3); go=G-sum(y.r-y.l for y in out); G2=m-sum(y.r-y.l for y in A2); D=K-tot
    check(D>=2*th*G-a*(n+1) and D>=2*b*q+2*th*go-a*(n+q+1),'Fact 5 outside')
    check(K>=F(4,3)*b*(n+N)+th*(F(4,9)*G+F(2,3)*G2)-a*(N+2*n+1),'(3)')
    check(K>=F(20,9)*m-F(10,9)*F(m,a+1)-F(8,3)*b-F(10,9)*(N+1)-a*(3*N+1),'before (4)')
    return F(K,m)
cnt=0; lo=99
while time.time()-t0<45 and cnt<600:
    a,b,m=random.choice(((2,2,6),(2,2,14),(2,3,24),(2,4,36),(3,3,30),(3,5,45),(2,6,60))); lo=min(lo,test(a,b,m,cnt%4)); cnt+=1
check(cnt>=50,'too few structural tests')
a,b,m=20,4000,400000; val=F(20,9)-F(10,9*(a+1))-F(3,2*b)*(3*a+F(10,9))-(F(8,3)*b+a+F(10,9))/m; check(val>F(211,100),'explicit parameters')
print(f'3 ok: lower-bound steps on {cnt} SP extensions; explicit instance bound {float(val):.4f}  [{time.time()-t0:.1f}s]')
# 4. exact optimum on all integer intervals in [0,m], m<=5, equals 2m-2
for m in range(2,6):
    iv=[(x,y) for x in range(m) for y in range(x+1,m+1)]; check(optimum(len(iv),interval_preds(iv),[y-x for x,y in iv])==2*m-2,f'all intervals m={m}')
print(f'4 ok: all integer intervals, T<=5: optimum 2T-2  [{time.time()-t0:.1f}s]\nALL CHECKS PASSED')
