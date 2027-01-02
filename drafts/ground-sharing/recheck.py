"""Repeats the 8-team census of run b with new code (b/verify.py does not): ordered pairs of single round robins on 8 teams, as halves, for which no pairing of all teams works.
Also: halves with the same rounds always work, and the printed 8-team timetable is among the failures. Imports nothing from b/."""
import sys
from itertools import combinations
n=8; E=list(combinations(range(n),2))
def match(s):
    return [[]] if not s else [[(s[0],b)]+m for b in s[1:] for m in match([x for x in s[1:] if x!=b])]
PM=[frozenset(m) for m in match(list(range(n)))]; by={e:[m for m in PM if e in m] for e in E}
def factorisations(free,acc):
    if not free: yield frozenset(acc); return
    e=min(free)
    for m in by[e]:
        if m<=free: yield from factorisations(free-m,acc+[m])
ALL=list(factorisations(frozenset(E),[])); ix={f:i for i,f in enumerate(ALL)}
def act(f,g): return frozenset(frozenset(tuple(sorted((g[a],g[b]))) for a,b in m) for m in f)
orb=[-1]*len(ALL); reps=[]
for i,f in enumerate(ALL):
    if orb[i]<0:
        reps.append(i); orb[i]=i; st=[f]
        while st:
            h=st.pop()
            for g in ((1,0,2,3,4,5,6,7),(1,2,3,4,5,6,7,0)):
                k=act(h,g); j=ix[k]
                if orb[j]<0: orb[j]=i; st.append(k)
size=[orb.count(r) for r in reps]
def links(F,G):
    """m link (opponent in the round) and g link (same opponent in the other half) as lists on positions 8*round+team."""
    m=[0]*112; at=[{},{}]
    for h,X in enumerate((F,G)):
        for r,M in enumerate(X):
            for a,b in M:
                p=8*(7*h+r); m[p+a]=p+b; m[p+b]=p+a; at[h][a,b]=p
    g=[0]*112
    for a,b in E:
        p,q=at[0][a,b],at[1][a,b]; g[p+a]=q+a; g[q+a]=p+a; g[p+b]=q+b; g[q+b]=p+b
    return m,g
def works(m,g,P):
    mate=[0]*8
    for a,b in P: mate[a]=b; mate[b]=a
    c=[None]*112
    for s in range(112):
        if c[s] is None:
            c[s]=0; st=[s]
            while st:
                u=st.pop(); d=1-c[u]
                for v in (m[u],g[u],u-u%8+mate[u%8]):
                    if c[v] is None: c[v]=d; st.append(v)
                    elif c[v]!=d: return False
    return True
order=list(PM)
def solvable(F,G):
    m,g=links(F,G)
    for k,P in enumerate(order):
        if works(m,g,P):
            if k: order.insert(0,order.pop(k))
            return True
    return False
ok=len(ALL)==6240 and len(reps)==6
print('single round robins',len(ALL),'class sizes',size)
same=all(solvable(ALL[r],ALL[r]) for r in reps); ok&=same; print('same rounds in both halves always works:',same)
fail=[sum(not solvable(ALL[r],G) for G in ALL) for r in reps]; tot=sum(a*b for a,b in zip(size,fail))
print('failures per class representative',fail,'total',tot,'of',6240**2,'= %.2f%%'%(100*tot/6240**2)); ok&=tot==141120
f=lambda t:frozenset(frozenset((int(p[0]),int(p[1])) for p in r.split()) for r in t.split('/'))
F=f('01 23 45 67/02 13 46 57/03 12 47 56/04 16 27 35/05 17 26 34/06 14 25 37/07 15 24 36'); G=f('01 24 37 56/02 15 34 67/03 14 26 57/04 17 25 36/05 16 23 47/06 13 27 45/07 12 35 46')
p=F in ix and G in ix and not solvable(F,G); ok&=p; print('printed 8-team timetable has no pairing:',p)
print('ALL OK' if ok else 'FAILED'); sys.exit(not ok)
