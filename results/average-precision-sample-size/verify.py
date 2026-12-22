"""Checks (1) the 3/8 theorem of proof.md, (2) the measured values, (3) the already-known bound below.
Exact check of  0.3874 <= Psi_1 <= 0.3877  (independent of the search code; standard library only).
J(r)=int r^2 - 2M int r(1-r) - M^2 + 2 int A C,  A=int_q^1 r/q', C=int_q^1 r(1-r)/q', M=int r.
State D=A-C>=0, C>=0, v=r in[0,1], backward time t=-log q: D'=v^2, C'=v(1-v), v'>=-v(1-v) (v/(1-v)*e^t nondecreasing).
Certificate at mass m: phi_m = 2AC + W with
 (N) -d phi/dv >= 0
 (T) phi - g_m - v^2 phi_D - v(1-v) phi_C + v(1-v) phi_v >= 0, g_m = v^2-2mv(1-v)-m^2+lam(v-m)+2AC
Then J(r) <= phi_m(0,0,0) for every admissible r with M=m."""
import json,sys,math
from fractions import Fraction as F
import os
H=os.path.dirname(os.path.abspath(__file__)); MU={'1':{0:1},'w':{1:1,2:-1},'v':{1:1},'u':{0:1,1:-1}}
def pmul(p,q):
    r={}
    for a,x in p.items():
        for b,y in q.items():
            k=tuple(i+j for i,j in zip(a,b)); r[k]=r.get(k,0)+x*y
    return r
def padd(*ps):
    r={}
    for p in ps:
        for k,v in p.items(): r[k]=r.get(k,0)+v
    return {k:v for k,v in r.items() if v!=0}
def sc(c,p): return {k:c*v for k,v in p.items()}
def d(p,i):
    r={}
    for k,v in p.items():
        if k[i]: l=list(k); l[i]-=1; r[tuple(l)]=r.get(tuple(l),0)+k[i]*v
    return r
def posdef(G):
    n=len(G); A=[r[:] for r in G]
    if any(A[i][j]!=A[j][i] for i in range(n) for j in range(n)): return False
    for k in range(n):
        if A[k][k]<=0: return False
        for i in range(k+1,n):
            f=A[i][k]/A[k][k]
            if f:
                for j in range(k,n): A[i][j]-=f*A[k][j]
    return True
def mon(d): return [(i,j) for i in range(d+1) for j in range(d+1-i)]
def basis(xb,vb): return [x+(k,) for x in mon(xb) for k in range(vb+1)]
def sos(spec,grams):
    tot={}; assert len(spec)==len(grams)
    for (e,mu,B),G in zip(spec,grams):
        assert len(G)==len(B); G=[[F(x) for x in r] for r in G]
        if not posdef(G): return None
        p={}
        for a,x in enumerate(B):
            for b,y in enumerate(B):
                k=(x[0]+y[0],x[1]+y[1],x[2]+y[2]); p[k]=p.get(k,0)+G[a][b]
        tot=padd(tot,pmul(p,{e+(k,):F(c) for k,c in MU[mu].items()}))
    return tot
E4=[((0,0),1),((1,0),0),((0,1),0),((1,1),0)]
def check(c,DV=6):
    m=F(c['m']); lam=F(c['lam']); W={tuple(map(int,k.split(','))):F(v) for k,v in c['phi'].items()}
    v={(0,0,1):F(1)}; w={(0,0,1):F(1),(0,0,2):F(-1)}; v2={(0,0,2):F(1)}; one={(0,0,0):F(1)}
    AC2={(1,1,0):F(2),(0,2,0):F(2)}; phi=padd(W,AC2)
    g=padd(v2,sc(-2*m,w),sc(-m*m,one),sc(lam,v),sc(-lam*m,one),AC2)
    T=padd(phi,sc(-1,g),sc(-1,pmul(v2,d(phi,0))),sc(-1,pmul(w,d(phi,1))),pmul(w,d(phi,2))); N=sc(-1,d(phi,2))
    if DV==0: assert N=={}
    sT=[];sN=[]
    for e,xb in E4: sT+=[(e,'1',basis(xb,(DV+2)//2)),(e,'w',basis(xb,DV//2))]; sN+=[] if DV==0 else [(e,'v',basis(xb,(DV-2)//2)),(e,'u',basis(xb,(DV-2)//2))]
    a=sos(sT,c['T']); b=sos(sN,c['N'])
    ok=a is not None and b is not None and padd(a,sc(-1,T))=={} and padd(b,sc(-1,N))=={}
    return ok,m,lam,W[(0,0,0)]
def upper(files,DV=6):
    P=[]
    for f in files:
        for c in json.load(open(os.path.join(H,'data',f))):
            ok,m,lam,b=check(c,DV)
            if not ok: print('FAILED certificate at m =',m); return None
            P.append((m,lam,b))
    P.sort(); assert P[0][0]==0 and P[-1][0]==1
    # between grid points use the convex combination of the two certificates; T loses at most dm*(dm+|dlam|)/4
    worst=max(max(x[2],y[2])+(y[0]-x[0])*((y[0]-x[0])+abs(y[1]-x[1]))/4 for x,y in zip(P,P[1:]))
    print(len(P),'certificates exact; sup J <=',float(worst)); return worst
# ---- lower bound: r=c on (0,s), r=q/(q+k) on (s,a) with k=s(1-c)/c, r=0 on (a,1); closed form with rational log enclosures
class I:
    def __init__(s,a,b=None): s.a=F(a); s.b=F(a if b is None else b)
    def __add__(s,o): o=o if isinstance(o,I) else I(o); return I(s.a+o.a,s.b+o.b)
    __radd__=__add__
    def __neg__(s): return I(-s.b,-s.a)
    def __sub__(s,o): return s+(-(o if isinstance(o,I) else I(o)))
    def __rsub__(s,o): return (-s)+o
    def __mul__(s,o):
        o=o if isinstance(o,I) else I(o); z=[s.a*o.a,s.a*o.b,s.b*o.a,s.b*o.b]; return I(min(z),max(z))
    __rmul__=__mul__
def ln(x,n=60):
    z=(x-1)/(x+1); s=2*sum(z**(2*k+1)/(2*k+1) for k in range(n)); e=2*abs(z)**(2*n+1)/((2*n+1)*(1-z*z)); return I(s-e,s+e)
def lower(c=F(6733,10000),s=F(141,1000),a=F(6615,10000)):
    k=s*(1-c)/c; X=s+k; Y=a+k; L=ln(Y/X)            # x=q+k runs over (X,Y)
    As=L; Cs=k/X-k/Y
    Ir=c*s+(Y-X)-k*L
    Ir2=c*c*s+(Y-X)-2*k*L+k*k*(1/X-1/Y)
    i1=s*(As*Cs+c*Cs+c*(1-c)*As+2*c*c*(1-c))        # int_0^s (As+c l)(Cs+c(1-c) l), l=log(s/q)
    # int_X^Y log(Y/x)(k/x-k/Y)dx = k L^2/2 - (k/Y)(Y-X-X L)
    i2=F(k,2)*(L*L)-(k/Y)*((Y-X)-X*L)
    J=Ir2-2*Ir*(Ir-Ir2)-Ir*Ir+2*(i1+i2); print('explicit curve: J in [%.10f, %.10f]'%(float(J.a),float(J.b))); return J.a
def simple():
    # one closed-form phi_m for all m: the stored certificates must carry exactly these coefficients
    for c in json.load(open(os.path.join(H,'data','simple.json'))):
        m=F(c['m']); f=F
        want={'0,0,0':f('0.399'),'1,0,0':f('0.48')-f('0.4')*m,'0,1,0':f('1.71')+f('0.77')*m,'2,0,0':f('0.16'),'1,1,0':f('-0.6'),'0,2,0':f('0.59')}
        if {k:F(v) for k,v in c['phi'].items()}!=want or F(c['lam'])!=f('0.4')*m-f('1.49'): return None
    return upper(['simple.json'],0)
# ---- scores whose precision never rises with recall (proof.md): exact identities and case inequalities
def monotone():
    P=[F(k,7)+F(1,3) for k in range(6)]; ok=True     # every polynomial below has degree <=4 in each variable, so 6 nodes per variable prove identity
    c_=lambda M:(5+2*M)/8
    B=lambda M:M*(5+2*M)**2/16-3*M*M
    def G(M,A,C,u): l=2*M-4*c_(M)**2; return u*u-2*M*u*(1-u)-M*M+l*(u-M)+2*A*C+2*A*u*(1-u)+2*C*u+4*u*u*(1-u)
    def g(M,A,C,v): l=2*M-4*c_(M)**2; return v*v-2*M*v*(1-v)-M*M+l*(v-M)+2*A*C
    dG=lambda M,A,C,u:-4*(3*u-c_(M))*(u-c_(M))+2*A*(1-2*u)+2*C
    R=lambda M,A,u,v:8*u*(u-c_(M))+2*v*(4*c_(M)-2-u)+2*A*(u-v)
    D=lambda f,h=F(1):(8*(f(h)-f(-h))-(f(2*h)-f(-2*h)))/(12*h)   # exact derivative for degree <=4
    for M in P:
        ok&=G(M,0,0,F(0))==B(M)==G(M,0,0,c_(M)); ok&=D(lambda h:B(M+h))==(12*M*M-56*M+25)/16
        c=c_(M);a=M/c; ok&=a*c*c*(5-4*c-a*(3-2*c))==B(M)
        for A in P:
            for C in P:
                for u in P:
                    ok&=D(lambda h:G(M,A,C,u+h))==dG(M,A,C,u)
                    GA=D(lambda h:G(M,A+h,C,u)); GC=D(lambda h:G(M,A,C+h,u))
                    for v in P: ok&=G(M,A,C,u)-g(M,A,C,v)-v*GA-v*(1-v)*GC==(u-v)*(dG(M,A,C,u)+R(M,A,u,v))
    # J of the two-piece curve from its integrals: int AC = 2 a c^2 (1-c), since int_0^a log(a/q)^2 dq = 2a
    for c in P:
        for a in P:
            m=a*c; ok&=a*c*c-m*m-2*m*a*c*(1-c)+4*a*c*c*(1-c)==a*c*c*(5-4*c-a*(3-2*c))
    # inequality T>=0 at every grid maximiser on the reachable set C>=A(1-v), as a separate attack on the case analysis
    import random; rnd=random.Random(3); low=1.0; f=float
    for _ in range(4000):
        M=rnd.uniform(.25,1);v=rnd.random();A=rnd.expovariate(1)*10**rnd.uniform(-2,1);C=A*(1-v)+(A*v*rnd.random() if rnd.random()<.6 else 0)
        us=[v+(1-v)*k/300 for k in range(301)];cc=(5+2*M)/8
        qa,qb,qc=-12.,16*cc-4*A,-4*cc*cc+2*A+2*C;ds=qb*qb-4*qa*qc
        if ds>0: us+=[x for x in ((-qb+z*ds**.5)/(2*qa) for z in(1,-1)) if v<x<1]
        u=max(us,key=lambda x:G(M,A,C,x)); T=G(M,A,C,u)-g(M,A,C,v)-v*(2*C+2*u*(1-u))-v*(1-v)*(2*A+2*u); low=min(low,T/(1+A))
    print('monotone case: identities exact',bool(ok),'; min slack at 4000 sampled states %.1e'%low); return bool(ok) and low>-1e-9 and B(F(1,2))==F(3,8)
def direct(c=.75,a=2/3,K=1e6,n=40000):
    # pi*sigma^2 of the 3/8 example straight from the influence function (not through J), pi=1/(1+K)
    k1=a*(1-c)/c; atoms=[(a,k1),(1-a,K-k1)]; x=[];q=k=0.
    for i,(dq,dk) in enumerate(atoms):
        T0=q+k;L=dq+dk;lo=1e-9 if i==0 else T0
        e=[lo*((T0+L)/lo)**(j/n) for j in range(n+1)]; 
        if i==0:e[0]=0.
        for s,t in zip(e,e[1:]): m=((s+t)/2-T0)/L; x.append((dq*(t-s)/L,dk*(t-s)/L,(q+dq*m)/((s+t)/2),(s+t)/2))
        q+=dq;k+=dk
    M=sum(y[0]*y[2] for y in x);u=w=v=0.
    for dq,dk,r,T in reversed(x):
        i=(1-r)*dq/T;j=r*dq/T; v+=dq*(r-M+u+i/2)**2+dk*(w+j/2)**2; u+=i;w+=j
    print('3/8 example from the influence function at pi=1e-6: %.6f'%v); return abs(v-.375)<1e-4
def saved():
    d=json.load(open(os.path.join(H,'data','realdata.json')));n=sorted(r['native'] for r in d['cells']);med=(n[5]+n[6])/2
    ok=len(n)==12 and abs(med-.1896)<1e-4 and n[-1]==.3057; bad=[]
    for r in d['cells']:
        for a,b in(('AP','native'),('AP0.01','pi0.01'),('AP0.001','pi0.001')):
            M=r[a]
            if r[b]>(M*(5+2*M)**2/16-3*M*M if M>=.25 else 2*M-3*M*M): bad.append((r['data'],r['model'],b))
    print('measured classifiers: median %.4f max %.4f; plug-in values above the monotone-score bound at the same AP:'%(med,n[-1]),bad); return ok and not bad
if __name__=='__main__':
    q=simple(); print('conjecture (<0.40) by the single quadratic phi:',q is not None and q<F('0.4'))
    lo=lower(); up=upper(['c1.json','c2.json','c3.json','c4.json'])
    ok=q is not None and q<F('0.4') and lo>=F('0.3874') and up is not None and up<=F('0.3877')
    print('0.3874 <= Psi_1 <= 0.3877 (known, Bushko 2026):',ok); ok=all([monotone(),direct(),saved(),ok]); print('ALL PASS' if ok else 'FAILED'); sys.exit(0 if ok else 1)
