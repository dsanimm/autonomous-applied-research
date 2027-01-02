"""Re-checks the claims of proof.md. Exit code 1 on any failure. About a minute."""
import os,sys
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
import numpy as np
from math import comb
from sympy import symbols,Rational,expand,rem,re,im,I,binomial,Poly,simplify
bad=[]
def ok(name,c):
    print(('ok   ' if c else 'FAIL ')+name,flush=True)
    if not c: bad.append(name)
# --- exact algebra (section 3)
C,S,q,s,t=symbols('C S q s t',real=True)
red=lambda e: expand(rem(expand(e),S**2+C**2-1,S))
w=2+4*q+(1-q)*C-I*(1+q)*S                      # w = p+e^{-3i tau}-q e^{3i tau}
dw=-3*(1-q)*S-3*I*(1+q)*C
E2=red(re(expand(w*w.conjugate()))+im(expand(w.conjugate()*dw)))
ok('arg identity |w|^2+Im(conj(w)w\')=(1-C)(2+18q+20q^2+4qC)',expand(E2-(1-C)*(2+18*q+20*q**2+4*q*C))==0)
N1=5*q**2+4*q*C-1
Ex=red((1+q)/3*re(expand(w**3*(C+I*S)))-N1*re(expand(w*w.conjugate())))
B=Poly(expand((3*Ex/2).subs({C:1-2*s,q:t/2})),s,t); cf=dict(B.terms())
ok('degree (4,4)',B.degree(s)<=4 and B.degree(t)<=4)
M=[[sum(cf.get((a,b),0)*Rational(comb(i,a),comb(4,a))*Rational(comb(j,b),comb(4,b)) for a in range(i+1) for b in range(j+1)) for j in range(5)] for i in range(5)]
print(M)
ok('Bernstein coefficients >=0, zero only at (0,4),(4,4)',all((M[i][j]>0)!=((i,j) in((0,4),(4,4))) and M[i][j]>=0 for i in range(5) for j in range(5)))
# --- curve identity: satellites = (-1)^j Gamma
def pos(N,F,inc,tt):
    k=np.arange(N);O=2*np.pi*k/N;u=tt+2*np.pi*((F*k)%N)/N;c,si=np.cos(inc),np.sin(inc)
    return np.stack([np.cos(O)*np.cos(u)-np.sin(O)*np.sin(u)*c,np.sin(O)*np.cos(u)+np.cos(O)*np.sin(u)*c,np.sin(u)*si],1)
e=0
for n in(1,2,5,8):
    N=2*n+3;j=np.arange(N);ss=np.pi*j/N;inc=.9;tt=.37;c2,s2=np.cos(inc/2)**2,np.sin(inc/2)**2
    xy=c2*np.exp(1j*(tt-ss))+s2*np.exp(1j*(5*ss-tt));z=np.sin(inc)*np.sin(tt-3*ss);X=pos(N,n,inc,tt);sg=(-1.)**j
    e=max(e,abs(X[:,0]+1j*X[:,1]-sg*xy).max(),abs(X[:,2]-sg*z).max())
ok('curve identity',e<1e-12)
# --- root identities of section 5
rng=np.random.default_rng(1);e=0
for _ in range(200):
    b5,b4,b3=rng.normal(size=3)+1j*rng.normal(size=3);P=np.array([b5,b4,b3,b3.conjugate(),b4.conjugate(),b5.conjugate()])
    x=np.sort(rng.uniform(0,np.pi,5));ze=np.exp(2j*x);SS=x.sum();Q=np.poly(ze)
    g=(np.polyval(P,ze)*np.exp(-5j*x)).real
    R=np.array([g[k]/(16*np.prod([np.sin(x[k]-x[m]) for m in range(5) if m!=k])) for k in range(5)])
    c1=np.exp(-1j*SS)*(R*ze).sum();c2_=np.exp(-1j*SS)*(R*ze**2).sum()
    sc=1+abs(R).sum()
    e=max(e,abs(R.sum()-2*(b5*np.exp(1j*SS)).real)/sc,abs(b4-(b5*Q[1]+c1))/sc,abs(b3-(b5*Q[2]+c1*Q[1]+c2_))/sc)
ok('partial-fraction identities',e<1e-9)
s2,c2,sc=np.sin(np.radians(5))**2,np.cos(np.radians(5))**2,np.sin(np.radians(10))/2
a=14/(c2-50*s2);h=(11*s2/2*a+1)/sc;K=(a+h)*5/32;print('radius constant at 10 deg',K);ok('radius constant<8',K<8)
# --- direct depth computation, independent of the curve
def mincount(X):
    N=len(X);i,j=np.triu_indices(N,1);m=np.cross(X[i],X[j]);m/=np.linalg.norm(m,axis=1)[:,None];V=m@X.T
    r=np.arange(len(i));V[r,i]=0;V[r,j]=0
    return min((V>1e-11).sum(1).min(),(V<-1e-11).sum(1).min())
T=lambda N,m:np.linspace(0,2*np.pi/N,m)+.0123
for n in list(range(1,13))+[20,30]:
    N=2*n+3;m=40 if n<13 else 9
    ok(f'n={n} at 1,10,35,60,70.5 deg',all(min(mincount(pos(N,n,np.radians(d),x)) for x in T(N,m))==n for d in(1,10,35,60,70.5)))
for n in(20,40):
    N=2*n+3;ok(f'n={n} fails at 73 deg',min(mincount(pos(N,n,np.radians(73),x)) for x in T(N,15))==n-1)
# radius 8N^3 at 10 deg: n-th largest x.p over triples of satellites
from itertools import combinations
for n in(1,2,3,5,8):
    N=2*n+3;Tr=np.array(list(combinations(range(N),3)));d=1
    for x in T(N,20):
        X=pos(N,n,np.radians(10),x);p=np.cross(X[Tr[:,1]]-X[Tr[:,0]],X[Tr[:,2]]-X[Tr[:,0]]);p/=np.linalg.norm(p,axis=1)[:,None];p=np.concatenate([p,-p])
        d=min(d,np.sort(p@X.T,axis=1)[:,-n].min())
    ok(f'n={n} 10 deg needs r/R={1/d:.1f} <= 8N^3={8*N**3}',0<1/d<=8*N**3)
# altitude needed near the best inclination: at least N^3/560, and at least N/3
for n in(2,4,7):
    N=2*n+3;Tr=np.array(list(combinations(range(N),3)));d=1
    for x in T(N,40):
        X=pos(N,n,np.radians(67),x);p=np.cross(X[Tr[:,1]]-X[Tr[:,0]],X[Tr[:,2]]-X[Tr[:,0]]);p/=np.linalg.norm(p,axis=1)[:,None];p=np.concatenate([p,-p])
        d=min(d,np.sort(p@X.T,axis=1)[:,-n].min())
    ok(f'n={n} 67 deg needs r/R={1/d:.1f}, bounds {max(N**3/560,N/3):.1f}',1/d>=max(N**3/560,N/3))
# lower bound: random circular orbits with unequal periods, 2n+2 satellites: some triple becomes coplanar
def rnd(N):
    A=rng.normal(size=(N,3));A/=np.linalg.norm(A,axis=1)[:,None];Bv=np.cross(A,rng.normal(size=(N,3)));Bv/=np.linalg.norm(Bv,axis=1)[:,None]
    return A,Bv,rng.uniform(.5,2,N)
good=True
for _ in range(60):
    A,Bv,o=rnd(4);tt=np.linspace(0,400,20001)[:,None,None];X=A*np.cos(o[:,None]*tt)+Bv*np.sin(o[:,None]*tt)
    good&=any((lambda D:D.min()<0<D.max())(np.einsum('ti,ti->t',X[:,a],np.cross(X[:,b],X[:,c]))) for a,b,c in combinations(range(4),3))
ok('4 satellites on random circular orbits: a triple product changes sign',good)
print('FAILED' if bad else 'ALL PASSED');sys.exit(bool(bad))
