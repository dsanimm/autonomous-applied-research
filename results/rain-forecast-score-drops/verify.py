"""Re-checks claim.md: exact integer checks of the certificates (widths 3,5,7), the lemma for widths >=9,
the constructed examples, random attacks on the 1/2 bound, and the summary of the rainfall results. ~1 min."""
import json,os,sys
import numpy as np
H=os.path.dirname(os.path.abspath(__file__));bad=[]
def ok(c,s):
    print(('ok   ' if c else 'FAIL ')+s);bad.extend([] if c else [s])
t=lambda w,j:max(w-abs(j),0)
def f1(name,h):
    if name[0]=='T':return t(int(name[1:]),h)
    w,s=map(int,name[1:].split(','));return 2*t(w,h)-t(w,h-s)-t(w,h+s)
# 1. certificates, all integers (multipliers in units of 1e-5, theta in tenths, theta-delta = (theta10-4)/10)
C=json.load(open(os.path.join(H,'certs.json')))
ok(sorted((c['n'],c['theta10']) for c in C)==[(n,q) for n in(3,5,7) for q in range(5,10)],'certificate table complete')
for c in C:
    n,q,lam=c['n'],c['theta10'],c['lam'];good=lam>0 and all(v>0 for v in c['c'].values())
    for i in range(n+6):
        for j in range(n+6):
            k=0
            for nm,v in c['c'].items():
                a,b=nm.split('*');k+=v*(f1(a,i)*f1(b,j)+f1(b,i)*f1(a,j))
            T=t(n,i)*t(n,j);U=t(n+2,i)*t(n+2,j)
            good&= lam*T-100000*U<=k and 10*k<=lam*q*T-100000*(q-4)*U
    ok(good,f'certificate n={n} theta={q/10}')
# 2. lemma for n>=7: n*T_{n+2} <= (n+6) T_n - n*k,  k=2tau(h)-tau(h-n)-tau(h+n), tau(j)=max(2-6|j|/n,0)
g=True
for n in range(7,400):
    tau=lambda j:max(2*n-6*abs(j),0)      # n*tau
    g&=all(n*t(n+2,h)<=(n+6)*t(n,h)-(2*tau(h)-tau(h-n)-tau(h+n)) for h in range(0,2*n+3))
ok(g,'lemma inequality, widths 7..399 (integers)')
ok(1-(11/15)**2<.5,'width 9 bound %.4f < 1/2'%(1-(11/15)**2))
# 3. examples
def box(X,n,per=False):
    r=n//2
    if per:
        for ax in(0,1):X=sum(np.roll(X,s,ax) for s in range(-r,r+1))
        return X
    P=np.pad(X,r+1).cumsum(0).cumsum(1);N,M=X.shape;R=2*r+1
    return P[R:R+N,R:R+M]-P[:N,R:R+M]-P[R:R+N,:M]+P[:N,:M]
def fss(A,B,n,per=False):
    a,b=box(A.astype(np.int64),n,per),box(B.astype(np.int64),n,per);return 2*(a*b).sum()/((a*a).sum()+(b*b).sum())
def example(m,sp=3,edge=False):
    c=3*m*m;q=int(np.ceil(c**.5));L=sp*q+4*m+20 if not edge else (3*c)//4+3
    A=np.zeros((L,L),np.int8)
    if not edge:
        for k in range(c):A[4+sp*(k//q),4+sp*(k%q)]=1
        B=A.copy();y=L-m-6;A[y:y+m,6:6+m]=1;B[y:y+m,L-m-6:L-6]=1
    return A,B
A,B=example(3);f0=A.mean();v=[fss(A,B,n) for n in range(1,2*A.shape[0]+2,2)];u=.5+f0/2
print('   small example: domain',A.shape,'rain cells each',A.sum(),B.sum(),'FSS',np.round(v[:4],4),'threshold',round(u,4),'end',v[-1])
ok(A.sum()==B.sum() and v[0]>=u and v[1]<u and v[-1]==1,'equal rain frequency; passes at 1, fails at 3, passes again')
ok(v[0]-v[1]>.3,'small example drop %.4f'%(v[0]-v[1]))
A,B=example(40);d=fss(A,B,1)-fss(A,B,3);ok(.49<d<.5,'large blocks: drop 1->3 = %.4f'%d)
# minimal binary double crossing found (periodic + padded forms) if recorded
# 4. attacks: random + hill-climbing binary pairs on tori, all odd widths
rng=np.random.default_rng(1);worst={}
for trial in range(1500):
    N=int(rng.integers(5,14));p=rng.choice([.05,.1,.25,.5]);A=rng.random((N,N))<p;B=rng.random((N,N))<p
    if trial%3==0:s=int(rng.integers(2,8));A=np.zeros((N,N),bool);A[::s,::s]=1;B=np.roll(A,(int(rng.integers(N)),int(rng.integers(N))),(0,1))
    if trial%3==1:C_=rng.random((N,N))<p;A=A&(rng.random()<.7)|C_;B=B|C_
    if not A.any() or not B.any():continue
    v=[fss(A,B,n,True) for n in range(1,N+3,2)]
    for i in range(len(v)-1):worst[2*i+1]=max(worst.get(2*i+1,0),v[i]-v[i+1])
print('   largest drops met by random attack:',{k:round(float(x),3) for k,x in sorted(worst.items())})
ok(max(worst.values())<.5,'no attack exceeds 1/2')
# 4b. smallest example, exact integers
A=np.zeros((5,5),int);B=A.copy()
for q in((0,0),(0,3),(4,0)):A[q]=1
for q in((0,0),(3,3),(4,0)):B[q]=1
def pe(A,B,n):a,b=box(A,n),box(B,n);return 2*int((a*b).sum()),int((a*a).sum()+(b*b).sum())
s=[pe(A,B,n) for n in(1,3,5,7,9)];ps=[2*25*p>=(25+3)*e for p,e in s]
ok(ps==[True,False,True,True,True],'5x5, three rain cells: scores '+', '.join(f'{p}/{e}' for p,e in s)+' against 0.56')
# 4c. domain-centred windows: bound 7/11 for 1->3; full-window convention: bound 1/2; sufficient condition
w3=0;w2=0;mono=used=0
for trial in range(3000):
    N=int(rng.integers(3,9));p=rng.choice([.06,.12,.3]);A=(rng.random((N,N))<p).astype(int);B=(rng.random((N,N))<p).astype(int)
    if trial%2:B|=A&(rng.random((N,N))<.8)
    if trial%3==0:A=np.zeros((N,N),int);A[tuple(rng.integers(0,N,2))]=1;B=np.roll(A,tuple(rng.integers(0,N,2)),(0,1))
    if not A.any() or not B.any():continue
    w3=max(w3,fss(A,B,1)-fss(A,B,3))
    Z=4*N;a,b=np.pad(A,(0,Z-N)),np.pad(B,(0,Z-N));v=[fss(a,b,n,True) for n in range(1,2*N+4,2)]
    w2=max(w2,max(v[i]-v[i+1] for i in range(len(v)-1)))
    fa,fb=np.fft.fft2(a),np.fft.fft2(b);co=lambda F:np.rint(np.fft.ifft2(F).real).astype(np.int64)
    rab=co(fa*fb.conj());rbar=co(abs(fa)**2+abs(fb)**2)
    j=np.arange(Z);j=np.minimum(j,Z-j);fold=lambda V:np.array([V[j==i].sum() for i in range(N)])
    good=True
    for ax in(0,1):
        U,W0=(rab,rbar) if ax==0 else (rab.T,rbar.T)
        for m in range(1,2*N+4,2):
            t_=np.maximum(m-j,0);X=fold(U@t_);W=fold(W0@t_);Q=np.outer(X,W)-np.outer(W,X)
            if (np.tril(Q)<0).any():good=False;break
        if not good:break
    if good:used+=1;mono+=all(v[i+1]>=v[i]-1e-12 for i in range(len(v)-1))
ok(w3<=7/11,'domain-centred windows, 1->3: largest fall met %.3f <= 7/11'%w3);ok(w2<=.5,'full windows: largest fall met %.3f <= 1/2'%w2)
ok(used>100 and mono==used,f'sufficient condition: {used} pairs satisfy it, all rise without a fall')
# 5. rainfall summary
f=os.path.join(H,'heldout_results.json')
if os.path.exists(f):
    R=json.load(open(f));print('   rainfall pairs',len(R));S=json.load(open(os.path.join(H,'heldout_summary.json')))
    M=[r for r in R if r['th'][0]=='p'];X=[r for r in R if r['th'][0]!='p']
    now=dict(matched=len(M),matched_rev=sum(r['rev'] for r in M),matched_maxstep=round(max(r['maxstep'] for r in M),4),fixed=len(X),fixed_rev=sum(r['rev'] for r in X),fixed_maxstep=round(max(r['maxstep'] for r in X),4))
    ok(all(S[k]==v for k,v in now.items()),'rainfall summary '+str(now))
sys.exit(1 if bad else 0)
