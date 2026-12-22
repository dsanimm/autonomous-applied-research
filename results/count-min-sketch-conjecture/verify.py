"""Independent re-check, exact integer/rational arithmetic. Uses none of the search code.
The sketch is simulated through level sets: L_j = {counters with value >= j}; inserting item set S adds S to L_j iff S is inside L_(j-1)
(and S not already inside L_j, in which case nothing changes at that level). L_0 = all counters. Estimate(Q) = #{j>=1 : Q inside L_j}."""
import itertools,sys,json
from fractions import Fraction as F
from math import comb
OK=True
def check(name,c):
    global OK; OK&=bool(c); print(('PASS ' if c else 'FAIL ')+name,flush=True)
def sets(m,d): return [sum(1<<i for i in c) for c in itertools.combinations(range(m),d)]
def ins(L,S):
    # value v of the smallest counter in S = number of levels containing S; level v+1 gains S's minimal counters
    v=0
    while v<len(L) and S&~L[v]==0: v+=1
    if v==len(L): return L+(S,)
    return L[:v]+(L[v]|S,)+L[v+1:]
def est_sum(L,m,d): return sum(comb(bin(x).count('1'),d) for x in L)      # sum over all queries Q
def stream_err(m,d,word):
    S=sets(m,d);k=max(word)+1;tot=0
    def rec(t,L,h):
        nonlocal tot
        if t==len(word): tot+=est_sum(L,m,d);return
        x=word[t]
        if x<len(h): rec(t+1,ins(L,h[x]),h)
        else:
            for s in (S if h else S[:1]): rec(t+1,ins(L,s),h+[s])     # first set fixed by symmetry
    rec(0,(),[]); return F(tot,len(S)**k)
def fresh_err(m,d,T):
    S=sets(m,d);D={():F(1)};memo={}
    def canon(L):   # nested sets: relabel counters by depth
        return tuple(bin(x).count('1') for x in L)
    for _ in range(T):
        N={}
        for c,p in D.items():
            if c not in memo:
                L=tuple((1<<a)-1 for a in c);q={}
                for s in S: z=canon(ins(L,s));q[z]=q.get(z,0)+1
                memo[c]=q
            for z,n in memo[c].items(): N[z]=N.get(z,0)+p*F(n,len(S))
        D=N
    return sum(p*sum(comb(a,d) for a in c) for c,p in D.items())/len(S)
W=lambda s:[ord(c)-97 for c in s]
# A. smallest reported counterexample
a,b=stream_err(9,7,W('abcdab')),fresh_err(9,7,6)
check(f'A  m=9 d=7 abcdab: {a} = {float(a):.6f} > all-distinct {b} = {float(b):.6f}',a>b and a==F(68863,31104))
# B. Theorem 1 (d=m-1)
def G(m): # gap polynomials
    return F(4*(7*m*m-6*m+2),m**4), sum(F(c,m**i) for i,c in enumerate([0,2,2,4,8,16,32,-200,260,-140,28]))
E=lambda g,m:F(12-g)/2+g/m
w=W('aabcddeeaabc')
check('B1 formulas = exhaustive error, m=4..8',all(stream_err(m,m-1,w)==E(G(m)[0],m) for m in range(4,9)))
check('B1b fresh formula = exact chain, m=3..15 (degree <=11 in 1/m, 13 points)',all(fresh_err(m,m-1,12)==E(G(m)[1],m) for m in range(3,16)))
P=[2,-26,28,0,16,32,-200,260,-140,28,0] # m^11 (G_fresh-G_stream), degree 10..0
check('B2 polynomial identity (12 points)',all((G(m)[1]-G(m)[0])*m**11==sum(c*m**(10-i) for i,c in enumerate(P)) for m in range(3,15)))
def shift(P,h):
    P=list(P);n=len(P)
    for i in range(n-1):
        for j in range(1,n-i): P[j]+=h*P[j-1]
    return P
check('B3 all coefficients positive after m=12+x',min(shift(P,12))>0)
# C. Theorem 2 constants and s=2 threshold
def cond(m,s):
    p=1-F(comb(m-s,s),comb(m,s));q=F(1,comb(m,s));return (2+p*(1-F(s,m))-2*q)*(1-15*p*p)-2
def poly_from(f,deg):  # exact interpolation in x at x=0..deg, Newton basis -> all forward differences positive => f>0 for integers x>=0
    v=[f(i) for i in range(deg+1)];out=[]
    while v: out.append(v[0]);v=[b-a for a,b in zip(v,v[1:])]
    return out
f=lambda x:cond(125+x,2)*(125+x)**4*(124+x)**3
check('C  s=2: mu(1-15p^2)>2 for every m>=125; fails at 124',min(poly_from(f,7))>=0 and f(0)>0 and f(8)==sum(comb(8,i)*c for i,c in enumerate(poly_from(f,7))) and cond(124,2)<=0)
# D. d=m-2 table, round robin over 4 items vs. upper bound for all-distinct
def pats():
    def g(pre,u,j):
        if len(pre)==4: yield pre,u,j;return
        for a in range(u+1):
            for b in range(a+1,max(u,a+1)+1): yield from g(pre+[(a,b)],max(u,b+1),j+(a>=u and b>=u))
    yield from g([],0,0)
R=[]
for pat,u,j in pats():
    n=u+1;y=[0]*n;H=[tuple(y)]
    for _ in range(50):
        for p in pat:
            v=min(y[c] for c in range(n) if c not in p);y=[x+1 if c not in p and x==v else x for c,x in enumerate(y)];H.append(tuple(y))
    for L in (1,2,3):
        D=[H[160+4*L][c]-H[160][c] for c in range(n)]
        if all((H[160+i][c]-H[160+i][e])*(D[c]-D[e])>0 for c in range(n) for e in range(n) if D[c]!=D[e] for i in range(4*L+1)): break
    else: check(f'pattern {pat} uncertified',False)
    R.append(([F(x,4*L) for x in D],u,j))
def rr(m):
    tot=F(0);cnt=F(0);d=m-2
    for r,u,j in R:
        w=F(1,2**j)
        for i in range(u): w*=m-i
        cnt+=w;lev=0;left=m;ev=F(0)
        for v in sorted(set(r)):            # E min over Q = sum of level widths * P(all chosen counters have rate >= v)
            ge=sum(1 for c in range(u) if r[c]>=v)+((m-u) if r[u]>=v else 0);ev+=(v-lev)*F(comb(ge,d),comb(m,d));lev=v
        tot+=w*ev
    assert cnt==comb(m,2)**4;return tot/comb(m,2)**4
def fresh_ub(m,g=3): # lags (a>=b) of the two lowest counters behind the maximum, lag capped at g
    n=comb(m,2);st=[(a,b) for a in range(g+1) for b in range(a+1)];P={};rew={}
    for s in st:
        P[s]={};rew[s]=F(0)
        for low_ex,wt in (((0,1),1),((0,),m-2),((1,),m-2),((),comb(m-2,2))):
            lag=[s[0],s[1],0,0]; lagS=[lag[i] for i in (0,1) if i not in low_ex]+[0]; hi=max(lagS)
            new=[lag[i]-(1 if i not in low_ex and lag[i]==hi else 0) for i in (0,1)]
            up=0
            if hi==0:   # all chosen counters at the max: they rise, every excluded counter falls one behind
                up=1;ex_hi=2-len(low_ex); new=[lag[i]+1 if i in low_ex else 0 for i in (0,1)]
                zeros=[i for i in (0,1) if i not in low_ex]
                for i in zeros[:ex_hi]: new[i]=1
            q=tuple(min(x,g) for x in sorted(new,reverse=True));P[s][q]=P[s].get(q,0)+F(wt,n);rew[s]+=F(wt*up,n)
    # stationary law by exact elimination on reachable class
    reach=[(0,0)]
    for s in reach:
        for q in P[s]:
            if q not in reach: reach.append(q)
    N=len(reach);M=[[P[c].get(r,F(0))-(r==c) for c in reach]+[F(0)] for r in reach];M[-1]=[F(1)]*(N+1)
    for c in range(N):
        i=next(i for i in range(c,N) if M[i][c]!=0);M[c],M[i]=M[i],M[c];iv=1/M[c][c];M[c]=[x*iv for x in M[c]]
        for r in range(N):
            if r!=c and M[r][c]!=0:
                k=M[r][c];M[r]=[x-k*z for x,z in zip(M[r],M[c])]
    return sum(M[i][N]*rew[s] for i,s in enumerate(reach))
# in case hi==0 with a lagging counter excluded, the other excluded counter is one of the maxima; if one of (0,1) has lag 0 it stands for it
T={m:(rr(m),fresh_ub(m)) for m in range(10,125)}
check(f'D  d=m-2, every m=10..124: round-robin rate > all-distinct upper bound (m=10: {float(T[10][0]):.6f} > {float(T[10][1]):.6f}; m=20: {float(T[20][0]):.6f} > {float(T[20][1]):.6f})',all(x>y for x,y in T.values()))
saved=json.load(open('data/table_d_m-2.json'));check('D2 agrees with the saved table of the other implementation',all([str(x) for x in T[m]]==saved[str(m)] for m in T))
sys.exit(0 if OK else 1)
