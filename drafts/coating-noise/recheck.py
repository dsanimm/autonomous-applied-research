"""Independent check of README.md and README.md in 40-digit arithmetic (own code, nothing imported from verify.py).
State E=r cos th, E'=-r sin th, tan th = n tan psi, psi = layer phase."""
import sys, random
from mpmath import mp, mpf, sqrt, log, atan, tan, pi, acosh, cosh, sin, cos, floor, matrix, findroot
mp.dps=40; OK=True
def chk(n,c,i=''):
    global OK; OK&=bool(c); print('PASS' if c else 'FAIL',n,i,flush=True)
f=mpf; nL,nH,gam=f('1.45'),f('2.10'),f('9.5'); n0,ns=f(1),nL; LH=[(nL,f(1)),(nH,gam)]
def psi(n,th): m=floor(th/pi+f(1)/2); return atan(tan(th-m*pi)/n)+m*pi
def prim(n,c,l,th):                                   # ln r - l*c*depth inside one material
    p=psi(n,th); return log(cos(p)**2+n*n*sin(p)**2)/2-l*c*p/(2*pi*n)
def dens(n,c,l,th): return ((n*n-1)*sin(th)*cos(th)-l*c/(2*pi))/(sin(th)**2+n*n*cos(th)**2)
def roots(a,b,c):
    if a==0: return [atan(-c/b)]
    d=b*b-4*a*c; return [] if d<0 else [atan((-b+s*sqrt(d))/(2*a)) for s in (1,-1)]
class W:
    def __init__(s,M,l):
        s.M,s.l=M,l; mu=l/(2*pi); c=[-pi/2,pi/2]
        for i,(a,x) in enumerate(M):
            for b,y in M[:i]: c+=roots(mu*(x-y),b*b-a*a,mu*(x*b*b-y*a*a))
        s.c=sorted(c); s.seg=[]; w=f(0)
        for a,b in zip(s.c,s.c[1:]):
            if b-a<f(10)**-30: continue
            j=max(range(len(M)),key=lambda j:dens(*M[j],l,(a+b)/2)); s.seg.append((a,b,j,w)); w+=s.d(j,a,b)
        s.G=w
    def d(s,j,a,b): # avoid the branch point at +-pi/2
        e=f(10)**-38; return prim(*s.M[j],s.l,b-e)-prim(*s.M[j],s.l,a+e)
    def at(s,th):
        N=floor(th/pi+f(1)/2); u=th-N*pi
        for a,b,j,w in s.seg:
            if u<=b: return N*s.G+w+(s.d(j,a,u) if u-a>f(10)**-30 else 0)
    def ext(s,q,lo,sgn):
        c=list(s.c)
        for n,x in s.M: c+=roots(s.l/(2*pi)*x,-(n*n-q*q),s.l/(2*pi)*x*q*q)
        c=[x-pi*floor((x-lo)/pi) for x in c]+[lo,lo+pi]
        return max((sgn*(s.at(x)+log(q*cos(x)**2+sin(x)**2/q)/2),x) for x in c)
    def stack(s,a,b):
        out=[]
        for k in range(int(floor(a/pi+f(1)/2)),int(floor(b/pi+f(1)/2))+1):
            for x,y,j,_ in s.seg:
                u,v=max(x+k*pi,a),min(y+k*pi,b)
                if v-u>f(10)**-25:
                    e=f(10)**-38; n=s.M[j][0]; t=(psi(n,v-e)-psi(n,u+e))/(2*pi*n)
                    if out and out[-1][0]==j: out[-1][1]+=t
                    else: out.append([j,t])
        return out
def T(st,M):                                          # standard characteristic matrix
    a,b,c,d=f(1),f(0),f(0),f(1)                       # [[a,ib],[ic,d]]
    for j,x in st:
        n=M[j][0]; p=2*pi*n*x; C,S=cos(p),sin(p); a,b,c,d=a*C-b*n*S,a*S/n+b*C,c*C+d*n*S,d*C-c*S/n
    return 4*n0*ns/((n0*a+ns*d)**2+(n0*ns*b+c)**2)
phi=lambda st,M:sum(M[j][1]*x for j,x in st)
def lam(M,x0): return findroot(lambda l:W(M,l).G,(f(x0),f(x0)*f('1.02')),solver='secant',tol=f(10)**-50)
ls=lam(LH,.33); w=W(LH,ls); A,tb=w.ext(ns,f(0),1); B,tf=w.ext(n0,-pi/2,-1); S=A+B
chk('k and S',abs(2*ls-f('.659719'))<1e-6 and abs(S-f('.254688'))<1e-6,(mp.nstr(2*ls,9),mp.nstr(S,7),'4e^-2S',mp.nstr(4*mp.exp(-2*S),6)))
line=lambda p,g: 4/nL*mp.exp(-(2*nH+8*nL*nH*p)/(nL*g+nH)*log(nH/nL)); env=lambda p:1/cosh(ls*p+S)**2
R={}
for N in range(3,27):
    st=w.stack(tf,tb+N*pi); p=phi(st,LH); t=T(st,LH); R[N]=(p,t,st)
    if abs(t/env(p)-1)>1e-25: chk('attained N=%d'%N,False)
chk('bound attained, N=3..26',True)
# growth per unit noise: quarter-wave cell = formula (4.24) of arXiv:2312.11317 for A=2pi[[0,1],[-nL^2,0]], B=(2pi/gam)[[0,1],[-nH^2,0]]
def grow(dL,dH):
    a,b=2*pi*nL*dL,2*pi*nH*dH; t=2*cos(a)*cos(b)-(nL/nH+nH/nL)*sin(a)*sin(b); return acosh(max(f(1),abs(t)/2))/(dL+gam*dH)
aa,bb,ab_=-8*pi**2*nL**2,-8*pi**2*nH**2/gam**2,-4*pi**2*(nL**2+nH**2)/gam; am=2/(pi*(sqrt(-2/aa)+sqrt(-2/bb)))*acosh(-ab_/sqrt(aa*bb))
cell=dict((j,x) for j,x in R[5][2][1:3]); v=grow(cell[0],cell[1])
chk('formula (4.24) is the quarter-wave cell, below the best doublet',abs(grow(1/(4*nL),1/(4*nH))-am)<1e-25 and abs(v-ls)<1e-25 and v>am,(mp.nstr(am,7),mp.nstr(v,7)))
for N in (4,5,6,7): p,t,st=R[N]; print('   N',N,'layers',len(st),'T',mp.nstr(t,5),'line7.9/T',mp.nstr(line(p,f('7.9'))/t,6),'noise of line at this T vs design',mp.nstr(p,7))
chk('7.9 line violated at N=5,6 (T<=0.1), not at N=7',R[5][1]<.1 and line(R[5][0],f('7.9'))>R[5][1]*f('1.026') and line(R[6][0],f('7.9'))>R[6][1] and line(R[7][0],f('7.9'))<R[7][1])
chk('any value rounding to 7.9 violated at N=5',all(line(R[5][0],f(g))>R[5][1] for g in ('7.85','7.9','7.95')))
g=(8*nL*nH*log(nH/nL)/(2*ls)-nH)/nL; a=[(N,mp.nstr(R[N][1],3),mp.nstr(line(R[N][0],g)/R[N][1],5)) for N in (20,25,26)]
chk('matched slope line violated down to T=1e-7',abs(g-f('7.9834'))<1e-4 and all(line(R[N][0],g)>R[N][1]*f('1.024') for N in R if R[N][1]<1e-3),(mp.nstr(g,6),a))
q=findroot(lambda p:line(p,f('7.9'))-f('6e-6'),19); l6=(acosh(1/sqrt(f('6e-6')))-S)/ls; print('   7.9 line at 6 ppm',mp.nstr(q,7),'bound',mp.nstr(l6,7),'deficit %',mp.nstr(100*(1-q/l6),3),'limit 4e^-2S*... crossing T',mp.nstr(env(findroot(lambda p:line(p,f('7.9'))/env(p)-1,6.5)),4))
ab,af=f('.37'),f('.05')-pi/2
def fN(M,N,l,T0):                                     # valid lower bound on noise of class N for EVERY l>0
    w=W(M,l); A,tb=w.ext(ns,ab,1); B,tf=w.ext(n0,af,-1); return (acosh(1/sqrt(T0))-N*w.G-A-B)/l,w,tb,tf
def gold(M,N,T0,a,b):                                 # crude maximiser, then parabolic steps
    r=(sqrt(f(5))-1)/2; a,b=f(a),f(b)
    for _ in range(42):
        x,y=b-r*(b-a),a+r*(b-a)
        if fN(M,N,x,T0)[0]>fN(M,N,y,T0)[0]: b=y
        else: a=x
    return (a+b)/2
def least(M,N,T0,lst,span=.07):
    L=[gold(M,i,T0,lst*(1-span),lst*(1+span)) for i in (N-1,N,N+1)]; v=[fN(M,i,l,T0) for i,l in zip((N-1,N,N+1),L)]
    _,w,tb,tf=v[1]; st=w.stack(tf,tb+N*pi); return [x[0] for x in v],L,st
for T0,N,val in (('6e-3',9,'9.0797'),('1e-4',16,'15.3004'),('6e-5',16,'16.0766'),('1e-5',19,'18.7863'),('6e-6',20,'19.5559')):
    v,L,st=least(LH,N,f(T0),ls); t=T(st,LH); p=phi(st,LH)
    chk('least noise at T=%s'%T0,abs(p-f(val))<6e-5 and abs(p-v[1])<1e-7 and abs(t/f(T0)-1)<1e-7 and v[0]>v[1]<v[2] and L[0]<ls<L[2],(mp.nstr(v[1],9),'explicit stack',mp.nstr(p,9),'T',mp.nstr(t,9),'neighbours',mp.nstr(v[0],6),mp.nstr(v[2],6),'layers',len(st),'lambdas',[mp.nstr(t,7) for t in L]))
qw=[[1 if i%2==0 else 0,1/(4*(nH if i%2==0 else nL))] for i in range(35)]; print('   35-layer quarter-wave: noise',mp.nstr(phi(qw,LH),7),'reduction %',mp.nstr(100*(1-p/phi(qw,LH)),5),'vs published 19.560: %',mp.nstr(100*(1-p/f('19.560')),3))
# random stacks against the bound (independent of envelope code)
random.seed(5); m=9; mp.dps=20
for _ in range(1500):
    st=[[ (i+1)%2, f(random.uniform(0,.4))/(nH if (i+1)%2 else nL)] for i in range(random.randint(1,30))]
    m=min(m,ls*phi(st,LH)+S-acosh(1/sqrt(T(st,LH))))
chk('1500 random stacks obey the bound',m>-1e-12,mp.nstr(m,4)); mp.dps=40
# ---- third material
mu=ls/(2*pi)
def cstar(n):
    F=lambda x:min(c+(n*n-k*k)*(tan(x)/mu+c)/(tan(x)**2+k*k) for k,c in LH)
    mp.dps=15; xs=[f(i)*pi/8000-pi/2 for i in range(1,8000)]; x=max(xs,key=F); lo,hi=x-pi/8000,x+pi/8000
    for _ in range(60):
        a,b=lo+(hi-lo)/3,hi-(hi-lo)/3
        if F(a)>F(b): hi=b
        else: lo=a
    r=F((lo+hi)/2); mp.dps=40; return +r
def swapH(n,c0): mp.dps=20; r=findroot(lambda c:W([LH[0],(n,c)],ls).G,(f(c0),f(c0)*f('1.01')),solver='secant'); mp.dps=40; return r
for n,c,s,tol in (('1.6',2.69,.82,.005),('1.75',4.54,2.95,.005),('2.0',7.99,7.45,.005),('3.0',35.8,33.2,.05)):
    n=f(n); C=cstar(n); H=swapH(n,s); G=lambda x:W(LH+[(n,C*f(x))],ls).G
    gain=lam(LH+[(n,C*f('.97'))],.3301)/ls-1
    chk('c*(%s)'%mp.nstr(n,3),abs(C-c)<=tol and abs(H-s)<=tol and G('.999')>1e-15 and abs(G('1.001'))<1e-30,('G above threshold',mp.nstr(G('1.001'),3),mp.nstr(C,5),'swap',mp.nstr(H,5),'rate gain at 0.97 c* %',mp.nstr(100*gain,3)))
M3=LH+[(f('1.75'),f(3))]; l3=lam(M3,.347); lx=lam([LH[0],M3[2]],.326); print('   rate vs L/H: ternary',mp.nstr(l3/ls,6),' X with silica only',mp.nstr(lx/ls,6)); chk('example rates',abs(l3/ls-f('1.052'))<1e-3 and abs(lx/ls-f('.989'))<1e-3)
T0=f('6e-6'); N=min(range(14,26),key=lambda N:max(fN(M3,N,l3*f(x),T0)[0] for x in ('.97','.985','1','1.015','1.03')))
v,L,st=least(M3,N,T0,l3); thin=[x for j,x in st if x<.035]
chk('ternary least noise at 6 ppm',abs(v[1]-f('18.5934'))<1e-4 and abs(T(st,M3)/T0-1)<1e-7 and abs(phi(st,M3)-v[1])<1e-7 and v[0]>v[1]<v[2] and L[0]<l3<L[2],(mp.nstr(v[1],8),'class',N,'layers',len(st),'thinner than .035:',len(thin),'neighbours',mp.nstr(v[0],7),mp.nstr(v[2],7)))
mt=[LH[0],M3[2]]; N=min(range(26,46),key=lambda N:max(fN(mt,N,lx*f(x),T0)[0] for x in ('.8','.85','.9','.95','1','1.05','1.1','1.15'))); v,L,st=least(mt,N,T0,lx,.3)
chk('X/silica least noise at 6 ppm',abs(v[1]-f('19.800'))<6e-4 and abs(T(st,mt)/T0-1)<1e-7 and v[0]>v[1]<v[2] and L[0]<lx<L[2],(mp.nstr(v[1],8),'class',N,'neighbours',[mp.nstr(t,8) for t in v],[mp.nstr(t/lx,8) for t in L],'T',mp.nstr(T(st,mt),9)))
sys.exit(0 if OK else 1)
