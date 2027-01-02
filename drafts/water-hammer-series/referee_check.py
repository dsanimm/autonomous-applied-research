"""Independent recomputation for the referee check (written before verify.py was read)."""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import sys, math, time
import numpy as np
T0=time.time()
def say(*a): print(*a, "[%.0fs]"%(time.time()-T0)); sys.stdout.flush()
bad=[]
def ck(name,ok,*info):
    say(("ok  " if ok else "FAIL"),name,*info)
    if not ok: bad.append(name)

def roots2(z,T1,T2,n):
    """first n roots of cos((T1+T2)w)=r cos((T1-T2)w), and rho=4/theta'"""
    r=(z-1)/(z+1); a=T1+T2; b=T1-T2; rr=abs(r)
    k=np.arange(n); lo=(k*np.pi+np.arccos(rr))/a; hi=((k+1)*np.pi-np.arccos(rr))/a
    f=lambda w: np.cos(a*w)-r*np.cos(b*w)
    s=np.sign(f(lo)); s[s==0]=1
    for _ in range(60):
        m=(lo+hi)/2; p=np.sign(f(m))==s; lo=np.where(p,m,lo); hi=np.where(p,hi,m)
    w=(lo+hi)/2
    # theta=2T1 w - arg((r-y)/(1-ry)), y=e^{-2iwT2}; theta'=2T1+2T2(1-r^2)/(1-2r cos+r^2)
    th=2*T1+2*T2*(1-r*r)/(1-2*r*np.cos(2*w*T2)+r*r)
    return w,4/th
def S(z,T1,T2,Tc,n=2000000):
    w,rho=roots2(z,T1,T2,n); u=w*Tc/2
    tail=(2/np.pi)*(2/np.pi)/(w[-1]*Tc/2)   # mean |sin| = 2/pi
    return float(np.sum(rho/w*np.abs(np.sin(u)/u))+tail)

def steps(z,T1,T2,tmax):
    """jump times and values of h_step/J from the 2-variable power series of M"""
    r=(z-1)/(z+1); A=int(tmax/(2*T1))+2; B=int(tmax/(2*T2))+2
    from scipy.signal import lfilter
    # M = (1-r y2+r y1-y1y2)/(1-r y2-r y1+y1y2): row a from row a-1, filter in y2
    C=np.zeros((A,B)); e=np.zeros(B); e[0]=1
    num0=np.array([1,-r]); num1=np.array([r,-1.0]); den=[1,-r]
    x=np.zeros(B); x[:2]+=num0; C[0]=lfilter([1],den,x)
    for a in range(1,A):
        x=lfilter([r,-1.0],[1],C[a-1])
        if a==1: x[:2]+=num1
        C[a]=lfilter([1],den,x)
    t=(2*T1*np.arange(A)[:,None]+2*T2*np.arange(B)[None]).ravel(); c=C.ravel()
    k=t<=tmax; t=t[k]; c=c[k]; o=np.argsort(t,kind="stable"); t=t[o]; h=np.cumsum(c[o])
    keep=np.append(np.diff(t)>1e-9,True)   # merge coincident arrivals
    return t[keep],h[keep]

# 1. S table and logarithm
q=math.sqrt(2); T1=q/(1+q); T2=1/(1+q)
for z,exp in((.25,(2.18,3.65,5.12)),(4,(3.11,4.58,6.04))):
    v=[S(z,T1,T2,2*x) for x in(.1,.01,.001)]
    ck("S table z=%g"%z,all(abs(a-b)<.0061 for a,b in zip(v,exp)),np.round(v,4),"increments*pi/2/ln10",np.round(np.diff(v)*math.pi/2/math.log(10),4))

# 2. modal series against the echo sum
for z in(.25,4,.6):
    t,h=steps(z,T1,T2,60.); H=np.concatenate([[0],np.cumsum(h[:-1]*np.diff(t))])
    I=lambda x: np.where(x<0,0,np.interp(x,t,H)+0)
    Tc=.3; x=np.linspace(Tc,58,4001); dir_=(I(x)-I(x-Tc))/Tc
    w,rho=roots2(z,T1,T2,6000); ser=np.zeros_like(x)
    for a,b in zip(w,rho): ser+=b/a*np.sinc(a*Tc/2/np.pi)*np.sin(a*(x-Tc/2))
    ck("mode series z=%g"%z,np.abs(ser-dir_).max()<2e-3,"max diff %.1e"%np.abs(ser-dir_).max(),"max|h| %.3f <= S %.3f"%(np.abs(dir_).max(),S(z,T1,T2,Tc)))

# 3. Kronecker: how near does the actual head come to S for a large closure time
z,Tc=.25,2*.1; w,rho=roots2(z,T1,T2,400); c=rho/w*np.sinc(w*Tc/2/np.pi); best=0; rng=np.random.default_rng(0)
for _ in range(60):
    x=rng.uniform(1,1e7,20000); p=(np.sin(np.outer(x,w[:12]))@c[:12]); i=np.argsort(-np.abs(p))[:20]
    best=max(best,np.abs(np.sin(np.outer(x[i],w))@c).max())
say("info random late times reach %.3f of S=%.3f (z=.25, Tc=.1 period)"%(best,S(z,T1,T2,Tc)))

# 4. Lemma 6 with mpmath series; Lemma 7 continuation mu = i tau
import mpmath as mp
mp.mp.dps=40
okc=True
for rho_ in(.05,.3,.6,.9,.99):
    R=mp.mpf(rho_)
    G=mp.taylor(lambda w: mp.acosh(mp.cos(w)/R),0,16); G2=mp.taylor(lambda w: mp.acosh(mp.cos(w)/R)**2,0,16)
    okc&=all(mp.re(G[k])<0 and mp.re(G2[k])<0 for k in range(2,17,2))
ck("coefficients of G, G^2 negative to order 16",okc)
mp.mp.dps=15
import cmath
def cont(r,x0,tmax=60.,dt=2e-4):
    # mu = i tau, tau>0; stay slightly off the axis so that branch points are passed on one side
    S_=complex(x0); tau=0.; prev=S_
    while tau<tmax:
        st=dt*(1 if tau<8 else 1+tau)
        tau=min(tau+st,tmax); mu=1j*tau+1e-3*min(tau,1)
        g=S_
        for _ in range(30):
            f=cmath.cos(g)-r*cmath.cos(mu*g); d=-cmath.sin(g)+r*mu*cmath.sin(mu*g); e=f/d; g-=e
            if abs(e)<1e-14: break
        S_=g
    return mu*S_
for r in(-.6,.6,.2):
    lim=[]; G0=math.acosh(1/abs(r))
    for j in range(5):
        x0=(math.acos(r)+2*math.pi*(j//2)) if j%2==0 else (2*math.pi*(j//2+1)-math.acos(r))
        lim.append(cont(r,x0))
    a=[round(l.real/math.pi) for l in lim]
    good=len(set(a))==5 and all(math.cos(k*math.pi)*r>0 for k in a) and all(abs(l-(k*math.pi+1j*G0))<.35*(1+abs(k)) for l,k in zip(lim,a))
    ck("continuation r=%g: limits a/pi"%r,good,a,"max |T-(a+iG0)| %.3f"%max(abs(l-(k*math.pi+1j*G0)) for l,k in zip(lim,a)))
# 5. integer relations among the first roots at sqrt2
mp.mp.dps=60; rt=[]
for z in(.25,):
    r=mp.mpf(z-1)/(z+1); m=(mp.sqrt(2)-1)/(mp.sqrt(2)+1); w,_=roots2(z,T1,T2,7)
    rt=[mp.findroot(lambda s: mp.cos(s)-r*mp.cos(m*s),mp.mpf(float(x))) for x in w]
rel=mp.pslq(rt,maxcoeff=10**6,maxsteps=10**5); ck("no integer relation <=1e6 among 7 roots (sqrt2, z=1/4)",rel is None,rel)
mp.mp.dps=15

# 6. Theorem 1 on random looped networks, direct characteristics
def net(rng):
    nn=rng.integers(3,7); E=[(i,int(rng.integers(0,i))) for i in range(1,nn)]
    for _ in range(rng.integers(0,3)):
        a,b=rng.choice(nn,2,replace=False); E.append((int(a),int(b)))
    Z=np.exp(rng.uniform(-1.5,1.5,len(E))); T=rng.integers(1,9,len(E)); res=[0]+([1] if rng.random()<.3 else [])
    # random divergence-free steady flow: random outlets at nodes, balance through a tree plus loop flows
    Q=rng.normal(size=len(E)); return nn,E,Z,T,res,Q
worst=0
for trial in range(400):
    rng=np.random.default_rng(trial); nn,E,Z,T,res,Q=net(rng)   # node imbalance is the outlet flow, shut at t=0
    f=[np.full(t,z*q/2) for t,z,q in zip(T,Z,Q)]; g=[-x for x in f]
    EN=.5*np.sum(Z*T*Q*Q); deg=[sum((a==n)+(b==n) for a,b in E) for n in range(nn)]; n_t=400; h=np.zeros((len(E),2,n_t))
    for it in range(n_t):
        inc=np.zeros(nn); Y=np.zeros(nn)
        for e,(a,b) in enumerate(E): inc[a]+=2*g[e][0]/Z[e]; inc[b]+=2*f[e][-1]/Z[e]; Y[a]+=1/Z[e]; Y[b]+=1/Z[e]
        H=inc/Y; H[res]=0
        for e,(a,b) in enumerate(E):
            h[e,0,it]=H[a]; h[e,1,it]=H[b]; ga=g[e][0]; fb=f[e][-1]
            f[e]=np.append(H[a]-ga,f[e][:-1]); g[e]=np.append(g[e][1:],H[b]-fb)
    for e,(a,b) in enumerate(E):
        for s,n in((0,a),(1,b)):
            d=int((2 if deg[n]==1 and n not in res else 1)*T[e])
            c2=np.concatenate([[0],np.cumsum(h[e,s]**2)]); worst=max(worst,(c2[d:]-c2[:-d]).max()/(4*Z[e]*EN))
ck("energy window bound, 400 random networks (ends of pipes)",worst<=1+1e-9,"largest ratio %.4f"%worst)

# 7. lossless instant-closure statistics quoted in the paper
def mx(z,ratio,per):
    a=ratio/(1+ratio); t,h=steps(z,a,1-a,2.*per); return np.abs(h).max()
rat=np.exp(np.linspace(-math.log(4),math.log(4),161)); rat2=np.linspace(.25,4,161)
for z in(.25,9/16,4):
    for nm,R in(("log",rat),("lin",rat2)):
        v=np.array([mx(z,x,5) for x in R]); say("info 161 ratios",nm,"z=%g median %.3f max %.3f"%(z,np.median(v),v.max()))
v=max(mx(z,x,5)/max(1,z) for z in np.exp(np.linspace(-math.log(16),math.log(16),10)) for x in np.exp(np.linspace(-math.log(10),math.log(10),500)))
say("info 10x500 grid: max / larger Joukowsky %.3f"%v)
say("info z=2, 97/1003: 1,5,500 periods",[round(mx(2,97/1003,p),3) for p in(1,5,500)])
def longrun(z,p,q_,per):
    r=(z-1)/(z+1); n=p+q_; B=min(p,q_); L=n+B; x=np.zeros(L+0); N=per*n; out={}; m=0; buf=np.zeros(n)  # h_step plateaus
    # (1-r y1)(..) recursion for plateau values: D*h = N(y)/(1-y) ; rhs constant after p+q steps
    rhs=np.zeros(n+1); rhs+=1; rhs[q_:]-=r; rhs[p:]+=r; rhs[n:]-=1
    i=0; marks=[5,50,500,20000]
    while i<N:
        k=min(B,N-i, min([mm*n for mm in marks if mm*n>i])-i)
        idx=np.minimum(np.arange(i,i+k),n)
        new=rhs[idx]+r*buf[n-p:n-p+k]+r*buf[n-q_:n-q_+k]-buf[:k]
        buf=np.concatenate([buf[k:],new]); i+=k; m=max(m,np.abs(new).max())
        if i%n==0 and i//n in marks: out[i//n]=round(float(m),3)
    return out
say("info long run z=1/4, 1393/985",longrun(.25,1393,985,20000))

# 8. worked example by characteristics, Darcy friction
def moc(Tc,ff,periods=90):
    g=9.81; a=1200.; L1,L2=707,500; D1,D2=.2,.4; A1,A2=math.pi*D1**2/4,math.pi*D2**2/4
    n=L1+L2; Q0=A1*1.; dt=1/a; B1,B2=a/(g*A1),a/(g*A2); R1,R2=ff/(2*g*D1*A1**2),ff/(2*g*D2*A2**2)
    B=np.r_[np.full(L2,B2),np.full(L1,B1)]; R=np.r_[np.full(L2,R2),np.full(L1,R1)]  # reservoir .. valve
    Q=np.full(n+1,Q0); H=200-np.r_[0,np.cumsum(R*Q0*Q0)]; H0=H[-1]; out=np.zeros(periods*2*n)
    for i in range(len(out)):
        cp=H[:-1]+B*Q[:-1]-R*Q[:-1]*np.abs(Q[:-1]); cm=H[1:]-B*Q[1:]+R*Q[1:]*np.abs(Q[1:])
        t=(i+1)*dt; qv=Q0*max(0,1-t/Tc); Hn=np.empty_like(H); Qn=np.empty_like(Q)
        Qn[1:-1]=(cp[:-1]-cm[1:])/(B[:-1]+B[1:]); Hn[1:-1]=cp[:-1]-B[:-1]*Qn[1:-1]
        Hn[0]=200; Qn[0]=(200-cm[0])/B[0]; Qn[-1]=qv; Hn[-1]=cp[-1]-B[-1]*qv; H,Q=Hn,Qn; out[i]=H[-1]-H0
    P=2*n; return out,P,dt
for Tc,ff in((.2,0),(.2,.02),(2*707/1200,0),(2*707/1200,.02)):
    o,P,dt=moc(Tc,ff,90 if ff==0 else 30); i=o.argmax()
    say("info example Tc=%.2f f=%.2f: first %.1f five %.1f all %.1f peak t=%.2f s min %.1f"%(Tc,ff,o[:P].max(),o[:5*P].max(),o.max(),(i+1)*dt,o.min()))
J=1200/9.81
for Tc in(.2,2*707/1200): say("info J %.1f JS %.1f energy bound %.1f"%(J,J*S(.25,707/1200,500/1200,Tc),J*math.sqrt(2*(707+.25*500)/1200/Tc)))
print("FAILED" if bad else "ALL CHECKS PASSED",bad); sys.exit(bool(bad))
