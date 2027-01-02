# Were the false optima with release-dependent head physical? Re-draws the instances of t4.py mode tail and records net head. Usage: b_tailcheck.py seeds...
import sys,random,os; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','b'))
import numpy as np
from t4 import build,run,climb,NEG
tot=0;F=[];CN={True:0,False:0}
for seed in map(int,sys.argv[1:]):
    random.seed(seed)
    for it in range(1000):
        T=random.randint(2,7); S=random.choice([8,14]); pm=random.choice([2,10,40]); p=[random.randint(0,pm) for _ in range(T)]
        A=random.choice([0,4,14]); a=[random.choice([0,random.randint(0,A)]) for _ in range(T)]; U=[random.randint(0,12) for _ in range(T)]
        L=[random.choice([0,random.randint(0,min(u,x))]) for u,x in zip(U,a)]
        h0=random.choice([1,1,5,20]); s0=random.randint(0,S); lo=[0]*T;hi=[random.choice([S,random.randint(3,S)]) for _ in range(T)]; lam=0
        if random.random()<.5: lo[-1]=hi[-1]=random.randint(0,hi[-1])
        else: lam=random.randint(0,pm*(h0+S))
        beta=random.choice([.1,.5,2]); R=build('tail',p,a,L,U,h0,S,lam,beta,.5); v,P=run(R,lo,hi,s0)
        if v is None: continue
        x=range(S+1); al=min((h0+.5*(s+z)-beta*(s+a[t]-z)) for t in range(T) for s in x for z in x if L[t]<=s+a[t]-z<=U[t]); pos=al>0; tot+=1; CN[pos]+=1
        for r in range(8):
            rng=np.random.default_rng(it*10+r); w=rng.normal(size=T)*30
            Q=[np.where(m>-1e17,w[t]*np.arange(S+1)[None,:]+rng.normal(size=m.shape)*60,NEG) for t,m in enumerate(R)]
            _,q=run(Q,lo,hi,s0); g,q=climb(R,lo,hi,s0,q)
            if g<v-1e-6:
                def hd(path): z=[s0]+path; return min(h0+.5*(z[t]+z[t+1])-beta*(z[t]+a[t]-z[t+1]) for t in range(T))
                x=range(S+1); al=min((h0+.5*(s+z)-beta*(s+a[t]-z)) for t in range(T) for s in x for z in x if L[t]<=s+a[t]-z<=U[t])
                F.append((seed,round(1-g/v,3) if v else 0,'min head: false',hd(q),'best',hd(P),'anywhere',al,dict(p=p,a=a,L=L,U=U,h0=h0,s0=s0,hi=hi,end=lo[-1],lam=lam,beta=beta,q=q,P=P,g=g,v=v))); break
    print(seed,tot,len(F),flush=True)
print('instances with net head positive for every allowed release:',CN[True],'others:',CN[False]);pf=[f for f in F if f[7]>0];print('false optima',len(F),'of which head positive everywhere',len(pf),'; head positive at the false optimum itself',sum(f[3]>0 for f in F))
for f in pf[:5]: print(f)
