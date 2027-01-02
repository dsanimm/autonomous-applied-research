"""Exact, independent check of what b/verify.py does not test: the effect of removing p on the total cost, the shifted games
of claim 1, the routing form of the 7-player game, and N(p)>=0, H(p)<=c({p}) there. Standard library only."""
from fractions import Fraction as F
from itertools import combinations
def rank(rows):
    rows=[[F(v) for v in r] for r in rows]; r=0
    for j in range(len(rows[0])):
        k=next((i for i in range(r,len(rows)) if rows[i][j]!=0),None)
        if k is None: continue
        rows[r],rows[k]=rows[k],rows[r]
        for i in range(len(rows)):
            if i!=r and rows[i][j]!=0:
                q=rows[i][j]/rows[r][j]; rows[i]=[a-q*b for a,b in zip(rows[i],rows[r])]
        r+=1
    return r
def subsets(P):
    P=sorted(P)
    return [frozenset(s) for k in range(len(P)+1) for s in combinations(P,k)]
def covering(P,listed):
    best={frozenset():F(0)}
    for T,w in listed:                       # each listed set used at most once
        for U,v in list(best.items()):
            V=U|T
            if V not in best or best[V]>v+w: best[V]=v+w
    return {S:min(v for U,v in best.items() if S<=U) for S in subsets(P)}
def game_ok(P,c):
    for S in c:
        for i in P-S: assert c[S]<=c[S|{i}]
    for S in c:
        for T in c:
            if not S&T: assert c[S|T]<=c[S]+c[T]
def certify(P,c,x,e,lam):
    """Lemma 1: positive balanced weights on proper sets, all at overcharge e, nothing above e, full rank"""
    X=lambda S:sum((x[i] for i in S),F(0))
    assert all(l>0 and S and S!=P for S,l in lam.items())
    for i in P: assert sum(l for S,l in lam.items() if i in S)==1
    assert all(X(S)-c[S]==e for S in lam) and all(X(S)-c[S]<=e for S in c if S and S!=P)
    assert rank([[int(i in S) for i in sorted(P)] for S in lam])==len(P)
    return X(P)
fs=frozenset
# five players: p=0, q=1, leaves 2,3,4
P=fs(range(5)); c=covering(P,[(fs({1,l}),6) for l in (2,3,4)]+[(P-{i},10) for i in (1,2,3,4)]+[(fs({0}),1)])
game_ok(P,c); assert c[P]==16==c[P-{0}]
lam={fs({1,l}):F(1,6) for l in (2,3,4)}; lam.update({P-{l}:F(1,6) for l in (2,3,4)}); lam[P-{1}]=F(1,2)
for d in (F(0),F(1,1000),F(1,2),F(1),F(7),F(100)):
    cd={S:v+(d if 0 in S else 0) for S,v in c.items()}; game_ok(P,cd)
    N={i:F(4) for i in P}; H={i:F(3) for i in P}; N[0]=d; H[0]=1+d
    assert certify(P,cd,N,F(2),lam)==cd[P]; assert certify(P,cd,H,F(0),lam)==13+d<cd[P]
    assert cd[P]-cd[P-{0}]==d and H[0]<=cd[fs({0})]
print('five players and shifts ok')
# family with m+3 players at m=6: p=0, a=1, b=2, leaves
m=6; P=fs(range(m+3)); L=range(3,m+3)
c=covering(P,[(fs({1,2,l}),8) for l in L]+[(P-{1},m+2),(P-{2},m+2)]+[(P-{l},m+6) for l in L]+[(fs({0}),m-2)])
assert c[P]==m+10==c[P-{0}] and c[fs({0})]==m-2
lam={fs({1,2,l}):F(1,3*m) for l in L}; lam.update({P-{l}:F(1,3*m) for l in L}); lam[P-{1}]=lam[P-{2}]=F(1,3)
N={0:F(0),1:F(5),2:F(5),**{l:F(1) for l in L}}; H={0:F(m-2),1:F(4),2:F(4),**{l:F(0) for l in L}}
assert certify(P,c,N,F(3),lam)==m+10; assert certify(P,c,H,F(0),lam)==m+6
print('family m=6 ok')
# seven players, equal costs, built as a routing game: a tour is allowed iff its customers lie in a listed set
T=[fs(t) for t in ((1,5,6),(3,5,6),(0,2,3,5),(0,4,6),(1,2,4),(0,1,3,4))]; P=fs(range(7))
S0=subsets(P); dist=lambda u,v:F(0) if (u=='depot')==(v=='depot') else F(1,2)
def tour(S): r=['depot',*sorted(S),'depot']; return sum(dist(a,b) for a,b in zip(r,r[1:]))
allowed=[S for S in S0 if S and any(S<=t for t in T)]
route={fs():F(0)}
for S in S0:
    if S:
        i=min(S); route[S]=min(route[S-t]+tour(t) for t in allowed if i in t and t<=S)
c=covering(P,[(t,1) for t in T]); assert c==route; game_ok(P,c); assert c[P]==3==c[P-{3}]
print('routing form ok'); print('ALL OK')
