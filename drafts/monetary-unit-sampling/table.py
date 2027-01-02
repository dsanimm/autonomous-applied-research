"""Simulations behind Table 1 and the values c_n, c in Remark 4 of paper.tex (about half a minute)."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
def sf(v):
    if v<.3: return 1.
    j=np.arange(1,60);return float(np.sum(2*(4*j*j*v*v-1)*np.exp(-2*j*j*v*v)))
g=lambda c: c*quad(lambda v:1-sf(v),0,1/c,limit=200)[0]
for al in (.05,.1,.2,.3): print('c_inf',al,brentq(lambda c:g(c)-al,.05,5))
print('EV',quad(sf,0,6,limit=300)[0])
rng=np.random.default_rng(1)
def V(n,R):
    o=[]
    for _ in range(max(1,R*n//2000000)+0):
        r=min(R,2000000//n);U=np.sort(rng.random((r,n)),1);i=np.arange(n)
        o.append((( i+1)/n-U).max(1)+(U-i/n).max(1))
    return np.concatenate(o)
for n in (5,8,10,12,15,20,25,30,40,50,60,100,200,400):
    v=V(n,400000);p=np.maximum(1-3*v,0);c=brentq(lambda c:np.maximum(1-c*v,0).mean()-.05,.2,50)
    print(n,'miss at lam=3: %.4f +- %.4f'%(p.mean(),p.std()/len(v)**.5),'c_n %.2f  /sqrt n %.3f'%(c,c/n**.5),'EV sqrt n %.3f'%(v.mean()*n**.5))
def sim(val,A,n,R):
    val=np.asarray(val,float);I=val.sum()/n;N=len(val);s=c=0;k=np.arange(n)*I;Ks=[]
    for _ in range(R):
        p=rng.permutation(N);cu=np.cumsum(val[p]);a=A[p]
        h=a[np.minimum(np.searchsorted(cu,k+rng.random()*I,side='right'),N-1)].sum();Ks.append(h)
        c+=not a[np.minimum(np.searchsorted(cu,k+rng.random(n)*I,side='right'),N-1)].any()
    Ks=np.array(Ks);return (Ks==0).mean(),c/R,Ks.var()
def b(a,m):return np.r_[np.zeros(a,bool),np.ones(m,bool)]
R=40000
print('grants equal',sim(np.r_[np.full(60,9480.),np.full(312,100.)],b(60,312),60,R))
for cv in (.02,.05,.1,.2):
    M=60 if cv<.0 else 120
    L=rng.normal(1,cv,M);L*=568800/L.sum();print('120 grants about 4740, cv',cv,L.max(),sim(np.r_[L,np.full(312,100.)],b(M,312),60,R))
print('120 equal',sim(np.r_[np.full(120,4740.),np.full(312,100.)],b(120,312),60,R))
for s in (1,1.5):
  L=np.exp(rng.normal(0,s,3000));
  for _ in range(100): L*=600000/L.sum();L=np.minimum(L,9999.999)
  o=np.argsort(L);A=np.zeros(3000,bool);A[o[np.cumsum(L[o])<=31200]]=True
  print('lognormal smallest',s,A.sum(),L.max(),sim(L,A,60,20000))
  q=rng.permutation(3000);A=np.zeros(3000,bool);A[q[np.cumsum(L[q])<=31200]]=True
  print('lognormal random',s,A.sum(),sim(L,A,60,20000))
