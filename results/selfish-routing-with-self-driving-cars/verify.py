"""Re-checks the claim: exact examples (rational arithmetic), multiplier conditions, the per-road
inequality on random roads, closed forms, and an LP that does not use the proof. Exit code 1 on failure."""
import sys, math
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog, minimize_scalar, brentq
bad=[]
def ok(name,c,info=''):
    print('PASS' if c else 'FAIL',name,info)
    if not c: bad.append(name)
def phi(V,s): X=min(V,(s+1)**(-1/s)); return X**(s+1)+V-X
def dphi(V,s): return 1.0 if V>=(s+1)**(-1/s) else (s+1)*V**s
def argmax(f):
    g=np.linspace(-9,6,3001); i=int(np.argmax([f(math.exp(u)) for u in g]))
    r=minimize_scalar(lambda u:-f(math.exp(u)),bounds=(g[max(i-1,0)],g[min(i+1,3000)]),method='bounded',options=dict(xatol=1e-13)); return math.exp(r.x),-r.fun
def two(k,s):
    xi=s/(s+1)**(1+1/s)
    if k**s>=s+1: return k**s,s+1.,s+1.
    R=1/(1-k*xi); return R,R,R
def one(k,s):
    V,R=argmax(lambda V:(1+V)/((k*V)**(-s)+phi(V,s))); return R,R*dphi(V,s),R*(s+1)*(k*V)**(-s)
def uni(k,s):
    V,R=argmax(lambda V:(1+V)/(V+(1+k*V)**(-s))); return R,R,1+(R-1)/k
def one_affine(k):
    if k<=6.4: return 4*(k+8+4*math.sqrt(5*k+4))/(64-k)
    V=brentq(lambda V:(1+2*V)/(V**3*(2+V))-k,1e-9,.5+1e-12); return (1+2*V)/(3*V*V)

# 1. examples recomputed from the network itself in exact arithmetic
def run(roads,q,z):
    c=[f(*a) for f,a in zip(roads,q)]; L=min(c)
    eq=all(ci==L for ci,a in zip(c,q) if sum(a)>0)
    assert [sum(a[i] for a in q) for i in (0,1)]==[sum(a[i] for a in z) for i in (0,1)]
    return eq,sum(ci*sum(a) for ci,a in zip(c,q))/sum(f(*a)*sum(a) for f,a in zip(roads,z))
for k in (Fr(1),Fr(3,2),Fr(2),Fr(3),Fr(4),Fr(9)):
    X=min(k/2,Fr(1)); e,r=run([lambda x,y:k*x+y,lambda x,y:x+k*y,lambda x,y:k],[(1,0),(0,1),(0,0)],[(0,X),(X,0),(1-X,1-X)])
    ok(f'two-sided affine example k={k}',e and r==(4/(4-k) if k<=2 else k),str(r))
for k in (Fr(1),Fr(4),Fr(9)):
    sq=Fr(math.isqrt(int(k))); V=1/sq
    e,r=run([lambda x,y:(k*x+y)/(1+k*V),lambda x,y:Fr(1)],[(V,1),(0,0)],[(0,1),(V,0)])
    ok(f'uniform affine example k={k}',e and r==1+k/(2*sq+1),str(r))
for k in (1,2,3,4,6.4,10,100):
    V,_=argmax(lambda V:(1+V)/(1/(k*V)+phi(V,1))); K=Fr(k); V=Fr(V); X=min(V,Fr(1,2))
    e,r=run([lambda x,y:(K*x+y)/(K*V),lambda x,y:x+y,lambda x,y:Fr(1)],[(V,0),(0,1),(0,0)],[(0,1),(X,0),(V-X,0)])
    ok(f'one-sided affine example k={k}',e and abs(float(r)-one_affine(k))<1e-9,f'{float(r):.6f}')

# 2. multiplier conditions (a)-(d) at the claimed values, and 3. the road inequality on random roads
rng=np.random.default_rng(0); worst=0
for s in (1,1.5,2,4):
  for k in (1,1.2,1.5,2,3,4,6.4,10,50):
    for name,f,l in (('two',two,1/k),('one',one,1),('uni',uni,k)):
        R,p,r=f(k,s); B=(s+1)**(s+1)/s**s; t=1+1e-6
        c=1<p<=R*t and 1<r<=R*t and p**(s+1)<=R*B*(p-1)**s*t and r**(s+1)<=R*B*(r-1)**s*t and p**(s+1)<=R*B*(l*(r-1))**s*t and r**(s+1)<=R*B*((p-1)/k)**s*t
        if not c: ok(f'conditions {name} k={k} s={s}',False)
        n=40000; kap=np.exp(rng.uniform(np.log(l),np.log(k),n)); ends=rng.random(n); kap[ends<.3]=l; kap[ends>.7]=k
        d=np.where(rng.random(n)<.6,s,rng.uniform(1,s,n)); T=np.where(rng.random(n)<.5,0,rng.exponential(size=n))
        v,w,x,y=np.exp(rng.normal(size=(4,n))*1.5)*(rng.random((4,n))<.75)
        lhs=(T+(kap*v+w)**d)*(p*x+r*y-(p-1)*v-(r-1)*w); rhs=R*(T+(kap*x+y)**d)*(x+y)
        m=rhs>0; worst=max(worst,(lhs[m]/rhs[m]).max()); 
        if (lhs[~m]>1e-12).any(): ok('zero-flow road',False)
ok('multiplier conditions, 108 cases',not any('conditions' in b for b in bad))
ok('road inequality, 4.3 million random roads',worst<=1+1e-6,f'largest lhs/rhs {worst:.6f}')
ok('affine closed forms',all(abs(one(k,1)[0]-one_affine(k))<1e-7 and abs(uni(k,1)[0]-1-k/(2*k**.5+1))<1e-7 for k in (1,2,3,4,6.4,10,100)))
ok('classical 4/3 at k=1',max(abs(f(1,1)[0]-4/3) for f in (one,uni,two))<1e-9)
ok('growth of one-sided value',abs(one_affine(1e6)/(2e6)**(2/3)*3-1)<.03)

# 4. independent LP over a grid of roads (equilibrium delay scaled to 1); a lower estimate, must not exceed the claim
def lp(ks):
    cols=[(0,1,1,0),(0,1,0,1)]
    for kap in ks:
        x,y=[g.ravel() for g in np.meshgrid(np.linspace(0,max(1,1/kap),21),np.linspace(0,max(ks),41))]
        for t in (0,.5):
            for mix in (0,.5,1):
                v,w=mix/kap,1-mix; cols+=list(zip(np.full(x.size,v+w),(x+y)*(t+(1-t)*(kap*x+y)),x-v,y-w))
    c=np.array(cols).T
    return -linprog(-c[0],A_eq=c[1:2],b_eq=[1],A_ub=-c[2:],b_ub=[0,0],method='highs-ds',options=dict(time_limit=20)).fun
for k in (2,3,4):
    a=[lp([1,(1+k)/2,k]),lp([k]),lp([1/k,1,k])]; b=[one(k,1)[0],uni(k,1)[0],two(k,1)[0]]
    ok(f'LP k={k}',all(.97*q<=u<=q+1e-6 for u,q in zip(a,b)),' '.join(f'{u:.4f}/{q:.4f}' for u,q in zip(a,b)))
print('one-sided, degree 4:',{k:round(one(k,4)[0],3) for k in (2,3,4)})
print('FAILED' if bad else 'ALL PASS',bad); sys.exit(bool(bad))
