"""Independent checker. No LP solver, no import of the search code. Integers only.
Part 1: every certificate, over a case list regenerated here. Part 2: brute force on concrete profiles. Part 3: rivals fail at size 6."""
import json,itertools,os,random,sys
from fractions import Fraction as F
from math import lcm
import numpy as np
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'data');K=8;ALPHA=[1,2,15,90,150,240,800,950]
L=lcm(*range(1,9));h=[sum(L//j for j in range(1,u+1)) for u in range(9)]
def need(c,msg):
    if not c: print('FAIL',msg);sys.exit(1)
pat=list(itertools.product((0,1),repeat=K));P=np.array(pat,dtype=np.int64)            # row = which chain members a voter approves
reps=np.zeros((len(pat),K+1),np.int64)
for k in range(1,K+1): reps[:,k]=reps[:,k-1]+P[:,k-1]
harm=np.array(h,np.int64)
def potential(chain,out):                                                              # voter potential (x L) for an alternative chain; index 8 = an outsider
    tot=np.zeros(len(pat),np.int64);u=np.zeros(len(pat),np.int64)
    for a,c in zip(ALPHA,chain): u=u+(P[:,c] if c<K else out);tot+=a*harm[u]
    return tot
base=potential(range(K),0);cache={}
def row(chain,lo):
    key=(chain,lo)
    if key not in cache:
        need(len(chain)==K and len(set(chain))==K and all(0<=c<=K for c in chain),'bad chain')
        if K in chain:
            need(lo>0,'outsider used where none exists');g0=potential(chain,0)-base;g1=potential(chain,1)-base
            cache[key]=np.stack([(lo-t)*g0+t*g1 for t in range(lo+1)])                 # lo * average over the lo outsiders
        else: cache[key]=np.stack([(potential(chain,0)-base)*max(lo,1)]*(lo+1))
    return cache[key]
def check(moves,Q,y,v,size,k):
    S=np.zeros_like(v);bound=0
    for i,c in y:
        need(isinstance(c,int) and c>=0,'multiplier');r=row(tuple(moves[i]),v.shape[0]-1);bound+=c*int(np.abs(r).max());S=S+c*r
    need(bound<2**62,'int64 overflow');mu=int((Q*v-S).max());need(mu*k<Q*size,f'ratio not below 1 k={k} size={size}');return F(mu*k,Q*size)
# ---- Part 0 : MAIN RULE. swap-stable PAV committee of size 7, then greedy deletion (chain members 0..6, member 6 deleted first)
def main_rule():
    d=json.load(open(f'{D}/cert_simple.json'));Q=d['Q'];pp=list(itertools.product((0,1),repeat=7));P7=np.array(pp,dtype=np.int64);u=np.zeros((128,8),np.int64)
    for k in range(1,8): u[:,k]=u[:,k-1]+P7[:,k-1]
    hh=np.array(h,np.int64);rowsets={}
    def rw(r,lo):
        if (tuple(r),lo) in rowsets: return rowsets[tuple(r),lo]
        if r[0]=='d':                       # deleting member j-1 from the size-j committee costs no more than deleting i<j-1
            _,j,i=r;need(2<=j<=7 and 0<=i<j-1,'row');g=hh[u[:,j]-P7[:,i]]-hh[u[:,j]-P7[:,j-1]];out=np.stack([g*max(lo,1)]*(lo+1))
        else:                               # swapping member q for an outsider does not raise PAV
            q=r[1];need(r[0]=='s' and lo>0 and 0<=q<7,'row');w=u[:,7]-P7[:,q];a=hh[w]-hh[u[:,7]];b=hh[w+1]-hh[u[:,7]];out=np.stack([(lo-t)*a+t*b for t in range(lo+1)])
        rowsets[tuple(r),lo]=out;return out
    got={(c[0],c[1],tuple(c[2]) if c[0]=='C' else c[2],c[3]):c[4] for c in d['certs']};worst={};cnt=0
    want=[('C',k,T,lo) for k in range(1,8) for lo in range(k+1) for r in range(k-lo+1) for T in itertools.combinations(range(7),r) if r+lo and (lo or max(T)>=k)]
    want+=[('E',k,l,c) for k in range(1,8) for l in range(1,k+1) for c in range(k,8)]
    for w in want:
        need(w in got,f'missing {w}');k=w[1]
        if w[0]=='C': T,lo=w[2],w[3];tin=P7[:,list(T)].sum(1) if T else np.zeros(128,np.int64);size=len(T)+lo;v=np.stack([(tin+t>u[:,k]).astype(np.int64) for t in range(lo+1)])
        else: l,c=w[2],w[3];low=(u[:,k]<l).astype(np.int64);size=l;v=np.stack([0*low,low]) if c==7 else np.stack([low*P7[:,c]])
        S=np.zeros_like(v);b=0
        for i,y in got[w]: need(isinstance(y,int) and y>=0,'mult');r=rw(d['rows'][i],v.shape[0]-1);b+=y*int(np.abs(r).max());S=S+y*r
        need(b<2**62,'overflow');mu=int((Q*v-S).max());need(mu*k<Q*size,f'ratio {w}');worst[w[0],k]=max(worst.get((w[0],k),0),F(mu*k,Q*size));cnt+=1
    print('MAIN RULE certificates',cnt,{f'{a}{k}':round(float(q),4) for (a,k),q in sorted(worst.items())})
main_rule()
total=0;worst={}
for tag in '1234567e':
    d=json.load(open(f'{D}/cert_{tag}.json'));need(d['alpha']==ALPHA,'alpha');Q=d['Q'];mv=d['moves'];got={}
    for c in d['certs']: got[(c[0],c[1],tuple(c[2]) if c[0]=='C' else c[2],c[3])]=c[4]
    want=[]
    if tag!='e':
        k=int(tag)
        for lo in range(k+1):
            for r in range(k-lo+1):
                for T in itertools.combinations(range(K),r):
                    if r+lo and (lo or max(T)>=k): want.append(('C',k,T,lo))
    else: want=[('E',k,l,c) for k in range(1,9) for l in range(1,k+1) for c in range(k,9)]
    for w in want:
        need(w in got,f'missing {w}');k=w[1]
        if w[0]=='C':
            T,lo=w[2],w[3];tin=P[:,list(T)].sum(1) if T else np.zeros(len(pat),np.int64)
            v=np.stack([(tin+t>reps[:,k]).astype(np.int64) for t in range(lo+1)]);size=len(T)+lo
        else:
            l,c=w[2],w[3];low=(reps[:,k]<l).astype(np.int64);size=l;v=np.stack([0*low,low]) if c==K else np.stack([low*P[:,c]])
        q=check(mv,Q,got[w],v,size,k);worst[(w[0],k)]=max(worst.get((w[0],k),0),q);total+=1
print('certificates checked',total);print({f'{a}{k}':round(float(q),4) for (a,k),q in sorted(worst.items())})
# ---- Part 2 : direct brute force
def chain_of(prof,m):
    n=len(prof);bc=[bin(i).count('1') for i in range(1<<m)];val={0:(0,())}
    for size in range(1,K+1):
        new={}
        for W,(x,ch) in val.items():
            for c in range(m):
                if W>>c&1: continue
                if W|1<<c not in new or x>new[W|1<<c][0]: new[W|1<<c]=(x,ch+(c,))
        val={W:(x+ALPHA[size-1]*sum(w*h[bc[b&W]] for b,w in prof),ch) for W,(x,ch) in new.items()}
    return max(val.values())[1]
def core_ratio(prof,m,W):
    n=sum(w for _,w in prof);k=len(W);w0=sum(1<<c for c in W);r=F(0)
    for T in range(1,1<<m):
        s=bin(T).count('1')
        if s<=k: r=max(r,F(k*sum(w for b,w in prof if bin(b&T).count('1')>bin(b&w0).count('1')),s*n))
    return r
def ejrp_ratio(prof,m,W):
    n=sum(w for _,w in prof);k=len(W);w0=sum(1<<c for c in W)
    return max(F(k*sum(w for b,w in prof if b>>c&1 and bin(b&w0).count('1')<l),l*n) for c in range(m) if not w0>>c&1 for l in range(1,k+1))
def phragmen(prof,m,K_):
    load=[F(0)]*len(prof);W=[]
    for _ in range(K_):
        opt=[]
        for c in range(m):
            s=[i for i,(b,w) in enumerate(prof) if b>>c&1]
            if c not in W and s: opt.append(((1+sum(load[i]*prof[i][1] for i in s))/F(sum(prof[i][1] for i in s)),c,s))
        opt.sort(key=lambda z:z[0]);need(len(opt)==1 or opt[0][0]<opt[1][0],'phragmen tie');W.append(opt[0][1])
        for i in opt[0][2]: load[i]=opt[0][0]
    return W
def seqpav(prof,m,K_):
    W=[];w0=0
    for _ in range(K_):
        sc=sorted(((sum(F(w,1+bin(b&w0).count('1')) for b,w in prof if b>>c&1),c) for c in range(m) if c not in W),reverse=True)
        need(len(sc)==1 or sc[0][0]>sc[1][0],'seqpav tie');W.append(sc[0][1]);w0|=1<<sc[0][1]
    return W
PH=[(7,22),(139,23),(147,22),(296,12),(348,28),(84,15),(336,33),(292,45)]
R=random.Random(7);tests=[(PH,9)]
for _ in range(14):
    m=9;tests.append(([(R.randrange(1,1<<m) if R.random()<.5 else (1<<R.randrange(m))|(1<<R.randrange(m)),R.randrange(1,30)) for _ in range(R.randrange(4,12))],m))
sp=os.path.join(D,'seqpav6.json')
if os.path.exists(sp): SP=[tuple(x) for x in json.load(open(sp))];tests.append((SP,9))
def pav(prof,W): s=sum(1<<c for c in W);return sum(w*h[bin(b&s).count('1')] for b,w in prof)
def simple(prof,m,rng):
    W=rng.sample(range(m),7)                                # any swap-stable committee, found by local search
    while True:
        cur=pav(prof,W);imp=[(q,c) for q in W for c in range(m) if c not in W and pav(prof,[x for x in W if x!=q]+[c])>cur]
        if not imp: break
        q,c=rng.choice(imp);W=[x for x in W if x!=q]+[c]
    order=[]
    while W: q=max(W,key=lambda q:(pav(prof,[x for x in W if x!=q]),rng.random()));order.append(q);W.remove(q)
    return order[::-1]
sc_=se_=F(0);RR=random.Random(11)
for prof,m in tests+[([(3,1),(6,1),(5,1)],9)]:
    ch=simple(prof,m,RR)
    for k in range(1,8): sc_=max(sc_,core_ratio(prof,m,ch[:k]));se_=max(se_,ejrp_ratio(prof,m,ch[:k]))
need(sc_<1 and se_<1,'simple brute');print('main rule brute force: max core ratio',float(sc_),'max EJR+ ratio',float(se_))
mc=me=F(0)
for prof,m in tests:
    ch=chain_of(prof,m)
    for k in range(1,9):
        me=max(me,ejrp_ratio(prof,m,ch[:k]))
        if k<=7: mc=max(mc,core_ratio(prof,m,ch[:k]))
need(mc<1 and me<1,'brute force');print('brute force profiles',len(tests),'max core ratio',float(mc),'max EJR+ ratio',float(me))
# ---- Part 3 : rivals
W=phragmen(PH,9,6);n=sum(w for _,w in PH);s=sum(1<<c for c in W);g=sum(w for b,w in PH if b&3==3 and bin(b&s).count('1')<2)
need(F(6*g,2*n)>=1,'phragmen EJR');print('sequential Phragmen size 6',W,'violates EJR: group',g,'of',n,'>= 2n/6 =',2*n/6)
if os.path.exists(sp):
    W=seqpav(SP,7,6);c=[x for x in range(7) if x not in W][0];s=sum(1<<x for x in W);g=sum(w for b,w in SP if b>>c&1 and not b&s);n=sum(w for _,w in SP)
    need(6*g>=n,'seqpav JR');print('sequential PAV size 6',W,'violates JR: group',g,'of',n)
# ---- Part 4 : the bound is nearly attained at 7, and the same rule started at 8 fails
def load_(f): return [tuple(x) for x in json.load(open(os.path.join(D,f)))]
A=load_('prof_K7_4.json');W=list(range(7));v0=pav(A,W)
need(all(pav(A,[x for x in W if x!=q]+[7])<=v0 for q in W),'swap-stable')
for j in range(3,8): need(all(pav(A,[x for x in range(j) if x!=j-1])>=pav(A,[x for x in range(j) if x!=i]) for i in range(j)),'deletion order')
q=ejrp_ratio(A,8,[0,1,2,3]);need(F(997,1000)<q<1,'near tight');print('near-tight profile at 7: ratio at size 4 =',float(q))
B=load_('prof_K8_4.json');al=sorted(((pav(B,W),W) for W in itertools.combinations(range(9),8)),reverse=True);need(al[0][0]>al[1][0],'tie');W=list(al[0][1])
while len(W)>4:
    o=sorted(((pav(B,[x for x in W if x!=q]),q) for q in W),reverse=True);need(o[0][0]>o[1][0],'tie');W.remove(o[0][1])
q=ejrp_ratio(B,9,W);s=sum(1<<c for c in W);jr=max(F(4*sum(w for b,w in B if b>>c&1 and not b&s),sum(w for _,w in B)) for c in range(9) if c not in W)
need(jr>=1,'JR failure at 8');print('start at PAV(8): size-4 committee',W,'violates JR, ratio',float(jr))
print('ALL OK')
