"""Extra checks for README.md, independent of verify.py: matrix formula with sparse but irreducible phase processes,
the quoted numbers, and the limit 'truth -> a, conjecture -> 1'. Exit code nonzero on failure."""
import numpy as np
one=lambda m:np.ones(m)
def stat(Q):
    m=len(Q); return np.linalg.solve(np.vstack([Q.T[:-1],one(m)]),np.r_[np.zeros(m-1),1.])
def scale(D0,D1):
    r=stat(D0+D1)@D1@one(len(D0)); return D0/r,D1/r
def chain(D0,D1,s,load):              # exact B_C/B_T; first-passage matrices from the empty system upward in occupancy
    m=len(D0); G=np.zeros((m,m))
    for n in range(s,0,-1):           # n free servers, service completions at rate (s-n)/load
        u=(s-n)/load; G=np.linalg.solve(u*np.eye(m)-D0-u*G,D1); G/=G.sum(1)[:,None]
    q=stat(D0+D1-s/load*(np.eye(m)-G)); return q@D1@one(m)
def formula(D0,D1,gam):               # eta/(g M^-1 1), G by functional iteration (stochastic start if gam<=1, zero start otherwise)
    m=len(D0); G=one((m,m))/m if gam<=1 else np.zeros((m,m))
    for _ in range(200000):
        H=np.linalg.solve(gam*np.eye(m)-D0-gam*G,D1); e=abs(H-G).max(); G=H
        if e<1e-15: break
    w,V=np.linalg.eig(G.T); i=np.argmax(w.real); g=V[:,i].real; g/=g.sum()
    return w[i].real/(g@np.linalg.solve(gam*np.eye(m)-D0-gam*G,one(m)))
def conj(D0,D1):
    m=len(D0); return stat(D0+D1)@D1@np.linalg.solve(np.eye(m)-D0-D1,D1@one(m))
def sw(a,b,r):
    x=r*(a-1)/(a-b); y=r*(1-b)/(a-b); return np.array([[-x-a,x],[y,-y-b]]),np.diag([a,b])*1.
def cyc(rates,q,jump=False):          # phases visited in a fixed cycle; if jump, one phase change carries an arrival
    m=len(rates); D1=np.diag(rates)*1.; D0=-np.diag(np.array(rates,float)+q)
    for i in range(m): (D1 if jump and i==0 else D0)[i,(i+1)%m]+=q[i]
    return scale(D0,D1)
worst=0
for M in (cyc([0,16,1],[.1,3,.1]),cyc([0,0,4,1],[1,.5,.2,.7],True),cyc([0,0,0],[1,2,3],True),cyc([5,0,1,0,2],[.3,.4,.2,.9,1.])):
    for ratio in (1/.7,1.,1/1.4):     # load/s
        worst=max(worst,abs(chain(*M,20000,20000*ratio)/formula(*M,1/ratio)-1))
print('formula against s=20000, sparse irreducible phases, load/s=1.43,1,0.71: worst relative error',worst); assert worst<1e-3
cl=lambda a,b,r:(lambda c,z:(1+c/(1+r-z),1+c/(1+r)))((a-1)*(1-b),((a+b+r)-np.sqrt((a+b+r)**2-4*a*b))/2)
for p in ((2,.5,.1),(1.3,.5,.2),(5,.9,.1),(3,0,.3)):
    t,k=cl(*p); M=sw(*p); print(p,'limit',t,'conjecture',k); assert abs(formula(*M,1.)-t)<1e-8 and abs(conj(*M)-k)<1e-10
t,k=cl(1.3,.5,.2); assert round(1/t,3)==.841 and round(1/k,3)==.889
t,k=cl(2,.5,10); assert round(100*(1-k/t),2)==.03
M=cyc([0,16,1],[.1,3,.1]); f,k=formula(*M,1.),conj(*M); print('three rates: limit',f,'conjecture',k); assert round(f,2)==1.98 and round(k,2)==2.64
for a in (1.5,5,50):
    e=1e-6; t,k=cl(a,1-e,e*e); print('a',a,'limit',t,'conjecture',k); assert abs(t/a-1)<1e-3 and abs(k-1)<1e-3
M=sw(1.3,.5,.2); pub=[(10,24,.82),(10,20,.82),(10,14,.83),(50,77,.82),(50,68,.83),(50,53,.84),(100,137,.82),(100,124,.83),(100,100,.84)]
d={L:[] for L in (10,50,100)}
for L,s,x in pub: d[L].append(abs(1/chain(*M,s,L)-x))
print('load/s range',min(L/s for L,s,_ in pub),max(L/s for L,s,_ in pub),'gap to simulation',{L:round(max(v),4) for L,v in d.items()})
assert max(d[50]+d[100])<.01 and max(d[10])<.0235
print('ALL OK')
