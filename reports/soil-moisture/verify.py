import os,sys
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[k]='1'
import numpy as np
from model import *
from roots import roots
F={'Pan':g_pan,'Mee':g_mee,'New':g_new}
from warm import second
bad=[]
def ck(n,ok,info=''):
    print('ok  ' if ok else 'FAIL',n,info)
    if not ok: bad.append(n)
rng=np.random.default_rng(5);R55=np.radians(55)
# 1 identities and conditions, loss-free
o1=o2=True;x=0
for d in np.linspace(.5,89.5,90):
    t=np.radians(d);c=np.cos(t);S=np.sin(t)**2
    e=np.linspace(max(1,np.tan(t)**2)*1.001,max(1,np.tan(t)**2)*1.001+100,3000);q=np.sqrt(e-S);H,V=fresnel(e,t)
    x=max(x,np.max(abs(V-((e*c-q)/(e*c+q))**2)),np.max(abs((1-V)/(1-H)-(q*q+S)/(c*q+S)**2)*(1-H)))
    o1&=np.all(np.diff(V/H)>0);o2&=np.all(np.diff((q*q+S)/(c*q+S)**2)>0)
ck('factorised Fresnel identities',x<1e-10,x);ck('(i),(ii) loss-free, 90 angles',o1 and o2)
# 2 lossy curves
m=np.linspace(.005,.5,4001);n=f=0
for fr,ds in ((1.41e9,(40,)),(6.9e9,(55,)),(10.65e9,(53,55))):
  for Tp in (1,10,20,35):
    for sd,cl in ((.9,.03),(.4,.2),(.2,.5),(.1,.6),(.6,.1)):
      for rb in (1.1,1.3,1.6):
        for e in [dobson(m,fr,Tp,sd,cl,rb)]+([mironov(m,cl)] if fr<2e9 else []):
          for d in ds:
            H,V=fresnel(e,np.radians(d));n+=1;f+=not(np.all(np.diff(V/H)>0) and np.all(np.diff((1-V)/(1-H))>0))
ck('(i),(ii) on lossy soil curves',f==0,(n,'curves'))
# 3 three formulas at exact states
g=rng.uniform(.01,.999,20000);w=rng.uniform(0,.3,20000);e=rng.uniform(2.5,40,20000);H,V=fresnel(e,R55)
rH,rV=rough(H,V,rng.uniform(.3,1,20000),rng.uniform(0,.4,20000));tH,tV=tb(rH,g,w),tb(rV,g,w)
z=max(np.max(abs(fn(1-rH,1-rV,tH,tV,w)-g)) for fn in F.values());ck('three formulas coincide at exact states',z<1e-7,z)
# 4 forward scan: count solutions, test bound
N=mu=vi=ms=0;m=np.linspace(.005,.5,4001)
for e,d in ((dobson(m),55),(dobson(m,6.9e9,20,.2,.5),55),(dobson(m,10.65e9,1,.9,.03),53),(mironov(m),40),(dobson(m,1.41e9),40)):
    t=np.radians(d);H,V=fresnel(e,t)
    for _ in range(1500):
        i=rng.integers(1,4000);w=rng.choice([0,.03,.07,.1,.2]);h=rng.choice([0,.1,.5,1.8,3.2]);Q=rng.choice([0,.1,.3])
        g=np.exp(rng.uniform(np.log(.002),0));s=np.exp(-h*np.cos(t)**2);rH,rV=rough(H[i],V[i],s,Q)
        U=[r for r in roots(tb(rH,g,w),tb(rV,g,w),m,H,V,s,Q,w)];U=[r for k,r in enumerate(U) if k==0 or r[0]-U[k-1][0]>1e-6];N+=1
        ms+=len(U)==0
        if len(U)>1: mu+=1;vi+=sum(r[1] for r in U)>=w/(1-w)*(1/s-1)
ck('no pair of solutions violates the bound',vi==0 and ms<=3,dict(cases=N,multiple=mu,violating=vi,not_found=ms))
# 6 examples outside the conditions
r=fresnel(dobson(np.array([.45])),R55);s=np.exp(-3.2*np.cos(R55)**2);a,b=rough(*r,s,.1);m2=np.linspace(.005,.5,100001);H,V=fresnel(dobson(m2),R55)
U=roots(tb(a,.012,.1)[0],tb(b,.012,.1)[0],m2,H,V,s,.1,.1);ck('two solutions below bound',len(U)==2,U)
t=np.radians(65);c=np.cos(t);S=np.sin(t)**2;q1=np.sqrt(3-S);e2=(S*S/c/c/q1)**2+S;H1,V1=fresnel(3.,t);H2,V2=fresnel(e2,t);g2=.9*np.sqrt(H1/H2)
ck('two solutions below Brewster',abs(tb(H1,.9,0)-tb(H2,g2,0))+abs(tb(V1,.9,0)-tb(V2,g2,0))<1e-12,(e2,g2))
m=np.linspace(.005,.5,9901);t=np.radians(40);U=second(t,mironov(m),m,np.abs(m-.03).argmin(),.3,0,1+6/290,np.exp(-.3*np.cos(t)**2),0)[2]
ck('two solutions, warm canopy',len(U)==2,U)
sys.exit(1 if bad else 0)
