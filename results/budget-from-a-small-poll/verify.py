"""Re-checks proof.md. Exit code 1 on any failure. About one minute, 2 threads."""
import sys,re,os,itertools
from math import comb,sqrt,log,exp,floor
from nash import nash,np
fail=[]
def chk(name,ok,info=''):
    print(('PASS ' if ok else 'FAIL '),name,info,flush=True)
    if not ok: fail.append(name)
def fam(rng,N,d):
    k=rng.integers(4)
    U=[np.exp(rng.normal(size=(N,d))*rng.choice([.3,2,6])),(rng.random((N,d))<.4)*1.,np.eye(d)[rng.integers(0,d,N)],rng.random((N,d))**8][k]
    U[U.sum(1)==0]=1; return U
# A. leave-one-out inequalities, fresh seed
rng=np.random.default_rng(20261222); W=dict(kkt=0,kkt_refit=0,identity=0,rho_hi=0,rho_lo=0,lev=0,trace=0,a=0,b=0)
for t in range(1200):
    d=int(rng.integers(2,8));N=int(rng.integers(1,30));lam=float(rng.choice([.2,1,d+2,sqrt(N/(d-1))]))
    U=fam(rng,N,d);x=nash(U,lam);v=U/(U@x)[:,None];T=N+lam*d;c=lam/(1+lam)
    W['kkt']=max(W['kkt'],abs(v.sum(0)+lam/x-T).max()/T);r=np.zeros(N)
    for i in range(N):
        O=np.delete(U,i,0);z=nash(O,lam,x0=x) if N>1 else np.full(d,1/d)
        r[i]=(U[i]@x)/(U[i]@z);q=x/z;W['kkt_refit']=max(W['kkt_refit'],abs((O/(O@z)[:,None]).sum(0)+lam/z-(T-1)).max()/T);rk=(O@x)/(O@z)
        W['identity']=max(W['identity'],abs((rk+1/rk-2).sum()+lam*(q+1/q-2).sum()-(1-1/r[i]))/T)
        W['rho_hi']=max(W['rho_hi'],q.max()/(1+1/lam));W['rho_lo']=max(W['rho_lo'],c/q.min())
    s=v*x;Hi=np.linalg.inv(s.T@s+lam*np.eye(d));P=Hi-np.outer(Hi@x,Hi@x)/(x@Hi@x);h=np.einsum('ij,jk,ik->i',s,P,s)
    W['lev']=max(W['lev'],((r-1)-(1+1/lam)**3*h).max()+1);W['trace']=max(W['trace'],h.sum()/(d-1))
    tot=(v*r[:,None]).sum(0);W['a']=max(W['a'],(tot/((1+1/lam)*(N+lam*(d-1)))).max())
    if lam==d+2: W['b']=max(W['b'],(tot/(N+d*(d+2))).max())
for k in W: chk('LOO '+k,W[k]<=(1e-9 if k in('kkt','kkt_refit','identity') else 1+1e-7),f'{W[k]:.3g}')
# algebra behind lam=d+2, as exact integers
chk('(d+3)^3(d-1)<=(d+2)^4',all((d+3)**3*(d-1)<=(d+2)**4 for d in range(1,2000)))
# B. lower bound: exact Bayes value vs closed form
def comps(n,d):
    for b in itertools.combinations(range(n+d-1),d-1):
        p=-1;o=[]
        for q in b+(n+d-1,): o.append(q-p-1);p=q
        yield o
worst=9
for d in (2,3,4):
    for n in (0,1,2,5,12):
        bayes=sum(sum(sqrt((a+1)*(a+2)) for a in o)**2 for o in comps(n,d))/comb(n+d-1,d-1)/((n+d)*(n+d+1))
        worst=min(worst,bayes-(1+(2*(sqrt(2)-1)*d-1)/(n+d+1)))
chk('lower bound below exact Bayes value',worst>=-1e-12,f'min slack {worst:.3g}')
# C. real ballots
here=os.path.dirname(os.path.abspath(__file__));w=[];S=[];d=None
txt=open(os.path.join(here,'data','french1.cat'),encoding='utf8').read().splitlines()
d=int(next(l for l in txt if l.startswith('# NUMBER ALTERNATIVES')).split(':')[1])
for l in txt:
    if l.startswith('#') or not l.strip(): continue
    a,b=l.split(':',1);m=re.match(r'\s*(\{[^}]*\}|\d+)',b)
    ids=[int(q) for q in re.findall(r'\d+',m.group(1))] if m else []
    if ids: w.append(int(a));row=np.zeros(d);row[np.array(ids)-1]=1;S.append(row)
S=np.array(S);w=np.array(w,float);pw=w/w.sum();print('ballots',int(w.sum()),'distinct',len(w),'options',d,'approvals per ballot',(S.sum(1)@pw).round(2))
G=lambda x:(S/(S@x)[:,None]).T@pw
rng=np.random.default_rng(7)
def hp(n,d,delta=.05):
    k=1/n;K=1+floor(log(n+d)/log(1+k));L=d*log(K)+log(d/delta);th=sqrt(2*d*L/n)
    return L/th,(1+k)*th/(1-exp(-th))*(1+d*L/(th*n))
R=60
for n in (100,400,1600):
    la=sqrt((n+1)/(d-1));ba=(1+sqrt((d-1)/(n+1)))**2;bb=1+d*(d+2)/(n+1);lh,bh=hp(n,d)
    out={k:[] for k in 'abhu'}
    for _ in range(R):
        cnt=rng.multinomial(n,pw).astype(float);I=cnt>0
        for k,l in zip('abhu',(la,d+2.,lh,1e-6)): out[k].append(G(nash(S[I],l,w=cnt[I])))
    for k,bd in (('a',ba),('b',bb)):
        g=np.array(out[k]);m=g.mean(0)-4*g.std(0,ddof=1)/sqrt(R)
        chk(f'n={n} rule {k}: fixed rival mean ratio',m.max()<=bd,f'max mean {g.mean(0).max():.3f} bound {bd:.3f}; mean of max {g.max(1).mean():.3f}')
    g=np.array(out['h']).max(1);chk(f'n={n} high-probability rule',(g>bh).mean()<=.05,f'worst {g.max():.3f} bound {bh:.3f}')
    g=np.array(out['u']).max(1);print(f'     n={n} almost no regularizer: median worst ratio {np.median(g):.3g}, max {g.max():.3g}')
print('bound (d=10,delta=.05):',{n:round(hp(n,10)[1],3) for n in (10**4,10**5,10**6)})
sys.exit(1 if fail else 0)
