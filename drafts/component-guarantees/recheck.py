"""Exact, independent check of what c/verify.py does not test. Standard library only; shares no code with it.
1 part A of proof.md: distance at least 1/4 from every separable function, and the unique tight lower guarantee.
2 README.md: which sums split, on finite grids in compact intervals, upper side (submodular) and lower side (supermodular)."""
import random
from fractions import Fraction as F
from itertools import product
random.seed(11)
def g(x,n): return F(1,n)+max(max(x),sum(x)-1)
# 1. weights +1,-2/3 (three times),+1/3 (three times) on corners with 0,1,2 ones: zero on separable functions, total size 4
w={x:{0:F(1),1:F(-2,3),2:F(1,3),3:F(0)}[sum(x)] for x in product((0,1),repeat=3)}
for a in range(3):
    for v in (0,1): assert sum(q for x,q in w.items() if x[a]==v)==0
assert sum(map(abs,w.values()))==4
for n in range(2,9): assert abs(sum(q*g(x,n) for x,q in w.items()))==1   # so sup |g-s| >= 1/4
# n=2: the tight splitting guarantee with prices 1/2 is at exactly 1/4 on the corners
assert max(abs(g(x,2)-sum(F(1,4)+max(F(a)-F(1,2),0) for a in x)) for x in w)==F(1,4)
grid=[tuple(F(a,2) for a in x) for x in product(range(3),repeat=3)]
for n in (2,3):
    for p in product(grid,repeat=n) if n==2 else (tuple(random.choice(grid) for _ in range(3)) for _ in range(4000)):
        W=sum(max(t[a] for t in p) for a in range(3)); assert sum(sum(t) for t in p)/n<=W<=sum(g(t,n) for t in p)
print('1 distance and lower side ok')
# 2. components on a 3-point grid of [0,1]
G=[F(0),F(2,5),F(1)]
maxt=lambda x,y:x*x+y*y+max(x,y)
rank=lambda x,y:2*max(x,y)+min(x,y)*min(x,y)/2
conc=lambda x,y:3*(x+y)-(x+y)**2
triv=lambda x,y:x-x*x+y-y*y
neg=lambda f:(lambda x,y:-f(x,y))
def submodular(f): return all(f(a,d)+f(b,c)>=f(a,c)+f(b,d) for a in G for b in G if a<b for c in G for d in G if c<d)
def tight_upper(W,T):
    """exact greedy: start valid, lower each type as far as the constraints allow"""
    f={x:F(random.randint(0,30),10) for x in T}
    s=max(W[x,y]-f[x]-f[y] for x in T for y in T)/2
    f={x:v+s for x,v in f.items()}
    for x in random.sample(T,len(T)): f[x]=max([W[x,x]/2]+[W[x,y]-f[y] for y in T if y!=x])
    assert all(f[x]+f[y]>=W[x,y] for x in T for y in T) and all(any(f[x]+f[y]==W[x,y] for y in T) for x in T)
    return f
def splits(f,T,k):
    z=(G[0],)*k
    return all(f[x]-f[z]==sum(f[z[:a]+(x[a],)+z[a+1:]]-f[z] for a in range(k)) for x in T)
def run(name,comps,want,reps,lower=False):
    k=len(comps); use=[neg(c) for c in comps] if lower else comps   # lower guarantees of W = -(upper guarantees of -W)
    assert all(submodular(c) for c in use)
    T=list(product(G,repeat=k)); W={(x,y):sum(c(a,b) for c,a,b in zip(use,x,y)) for x in T for y in T}
    bad=sum(not splits(tight_upper(W,T),T,k) for _ in range(reps)); print('2',name,'non-splitting',bad,'of',reps); assert (bad==0)==want
for lower in (False,True):
    s=(lambda f:neg(f)) if lower else (lambda f:f); t='lower ' if lower else 'upper '
    run(t+'max',[s(maxt)],True,30,lower); run(t+'concave+trivial',[s(conc),s(triv)],True,100,lower)
    run(t+'max+ranked',[s(maxt),s(rank)],True,200,lower); run(t+'max+ranked+trivial',[s(maxt),s(rank),s(triv)],True,40,lower)
    run(t+'concave+max',[s(conc),s(maxt)],False,200,lower); run(t+'concave+concave',[s(conc),s(conc)],False,200,lower)
    run(t+'max+ranked+max',[s(maxt),s(rank),s(maxt)],False,40,lower)
print('ALL OK')
