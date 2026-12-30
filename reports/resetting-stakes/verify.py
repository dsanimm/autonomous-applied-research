"""Re-checks examples from the proofs. NumPy/SciPy. Exits nonzero on failure. About a minute or less.
usage: verify.py [long|two|break|risk|stakes|crash]   (no argument = all parts)
long  : any number of long-only assets, log utility: monotone, with duality bounds, and the proof's certificate
two   : one risky asset + cash with leverage/shorts: monotone; fixed-position concavity; caps below 1 reverse
break : three assets with borrowing: exact-rational certificates of reversal; construction for small eps
risk  : power utility, holdings that ride
stakes: fixed currency stakes for n rounds, any utility exponent
crash : small ordinary moves plus a rare crash"""
import itertools, math, sys, warnings
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
from borrow import copt
from signed import opt
warnings.filterwarnings("ignore",category=RuntimeWarning)
rng=np.random.default_rng(7); fails=[]; part=sys.argv[1] if len(sys.argv)>1 else 'all'
def check(name,ok,info=''):
    print(('ok   ' if ok else 'FAIL ')+name,info,flush=True)
    if not ok: fails.append(name)
def types(A,p,n):
    k=len(p);C=np.array([c for c in itertools.product(range(n+1),repeat=k) if sum(c)==n])
    mult=np.array([math.factorial(n)/math.prod(math.factorial(i) for i in c) for c in C])
    return mult*np.prod(p**C,1),np.prod(A[None]**C[:,:,None],1)
def solve(A,p,n,gam=0.):
    """long-only optimum: lower and duality upper bound on log certainty equivalent, weights"""
    P,R=types(A,p,n);m=A.shape[1]
    f=lambda w:-(P*np.log(R@w)).sum() if gam==0 else -(P*(R@w)**gam).sum()
    d=lambda w:-((P*(R@w)**(gam-1))@R)*(1 if gam==0 else gam)
    z=minimize(f,np.full(m,1/m),jac=d,method='SLSQP',bounds=[(1e-14,1)]*m,constraints=dict(type='eq',fun=lambda w:w.sum()-1,jac=lambda w:np.ones(m)),options=dict(ftol=1e-15,maxiter=200))
    w=np.maximum(z.x,1e-14);w/=w.sum()
    for it in range(1500):
        W=R@w;c=P*W**(gam-1);U=(c*W).sum();g=(c@R)/U
        if g.max()-1<1e-11:break
        w=w*g;w/=w.sum()
    W=R@w;U=(P*W**gam).sum();g=((P*W**(gam-1))@R).max()/U
    lo=(P*np.log(W)).sum() if gam==0 else np.log(U)/gam
    return lo,lo+np.log(max(g,1)),w
def mono(gam,trials,nmax):
    worst=-9;gap=0;ni=0
    for t in range(trials):
        k=rng.integers(2,4);m=rng.integers(1,4);s=10**rng.uniform(-.7,.5)
        A=np.exp(s*rng.normal(size=(k,m)));p=rng.dirichlet(np.ones(k)*2)+1e-3;p/=p.sum()
        A/=np.exp(p@np.log(A)-rng.normal(size=m)*.05*s)
        if t%10==0:A[0,0]=0.
        A=np.c_[np.ones(k),A];L=[solve(A,p,n,gam) for n in range(1,nmax+1)]
        if L[0][2].max()>.999:continue
        ni+=1;gap=max(gap,max(l[1]-l[0] for l in L))
        worst=max(worst,max(L[n][0]/(n+1)-L[n-1][1]/n for n in range(1,nmax)))
    return worst,gap,ni
if part in('long','all'):
    w,g,ni=mono(0.,120,4)
    check('long-only monotone',w<1e-9 and g<1e-6 and ni>60,f'max[g(n+1)-g(n)]={w:.1e} duality gap<={g:.0e} interior cases={ni}')
    bad=-9;iden=0
    for t in range(40):
        A=np.c_[np.ones(3),np.exp(rng.normal(size=(3,2)))];p=rng.dirichlet(np.ones(3))
        for n in(1,2,3,4):
            lo,up,w=solve(A,p,n);idx=np.array(list(itertools.product(range(3),repeat=n+1)));P=p[idx].prod(1);R=A[idx].prod(1);lq=0
            for j in range(n+1):lq=lq-np.log(A[np.delete(idx,j,1)].prod(1)@w)/n
            bad=max(bad,((P*np.exp(lq))@R).max()-1-10*(up-lo));iden=max(iden,abs(-(P*lq).sum()-(n+1)/n*lo))
    check('certificate feasible and has the stated value',bad<1e-9 and iden<1e-9,f'{bad:.0e} {iden:.0e}')
if part in('two','all'):
    def law1(r,p,n):
        P,R=types(np.asarray(r,float)[:,None],np.asarray(p,float),n);return P,R[:,0]
    def one(r,p,n,lo,hi):
        P,R=law1(r,p,n)
        if R.max()>1:lo=max(lo,-1/(R.max()-1)*(1-1e-13))
        if R.min()<1:hi=min(hi,1/(1-R.min())*(1-1e-13))
        d=lambda K:(P*(R-1)/(1+K*(R-1))).sum()
        if d(lo)<=0:K=lo
        elif d(hi)>=0:K=hi
        else:
            for _ in range(70):
                K=(lo+hi)/2
                if d(K)>0:lo=K
                else:hi=K
        return (P*np.log1p(K*(R-1))).sum(),K
    worst=-9;out=0;c=0;conc=-9
    for t in range(700):
        m=rng.integers(2,5);s=10**rng.uniform(-1,.6);r=np.exp(s*rng.normal(size=m)+rng.normal()*s*.5);p=rng.dirichlet(np.ones(m))+1e-5;p/=p.sum()
        if r.max()<1.01 or r.min()>.99:continue
        S,L=rng.choice([0,.5,1,1e9]),rng.choice([1,1.5,3,1e9])
        g=[one(r,p,n,-S,L) for n in range(1,6)];c+=1;out+=not 0<=g[1][1]<=1
        worst=max(worst,max(g[n][0]/(n+1)-g[n-1][0]/n for n in range(1,5))/max(g[0][0],1e-3))
        # leveraged case: keep the excess e=K-1 (it can be ~1e-16) and use W=R+e(R-1) to avoid cancellation
        for lev,K in((0,-rng.uniform(.01,.99)/(r.max()**5-1)),(1,rng.uniform(.01,.99)*r.min()**5/(1-r.min()**5))):
            V=np.array([0.]+[(lambda PR:(PR[0]*(np.log(PR[1]+K*(PR[1]-1)) if lev else np.log1p(K*(PR[1]-1)))).sum())(law1(r,p,n)) for n in range(1,6)])
            conc=max(conc,(np.diff(V,2)/np.abs(V).max()).max())
    check('two assets, limits [-S,L] containing [0,1]: monotone',worst<1e-9 and out>100,f'max relative rise={worst:.1e} cases={c}, optimum short/leveraged in {out}')
    check('fixed short/leveraged position: total growth concave in n',conc<1e-9,f'{conc:.1e}')
    g=[one([1.5,.9],[.9,.1],n,0,.5)[0]/n for n in range(1,7)]
    check('cap K<=0.5 reverses the order',all(b>a for a,b in zip(g,g[1:])),np.round(g,4))
# exact certificates -------------------------------------------------------------------------
def exact_paths(A,p,n):
    for c in itertools.product(range(len(p)),repeat=n):
        yield math.prod(p[i] for i in c),[math.prod(A[i][a] for i in c) for a in range(3)]
def solve3(M,y):
    M=[r[:]+[v] for r,v in zip(M,y)]
    for i in range(3):
        k=next(j for j in range(i,3) if M[j][i]!=0);M[i],M[k]=M[k],M[i];M[i]=[x/M[i][i] for x in M[i]]
        for j in range(3):
            if j!=i:M[j]=[x-M[j][i]*z for x,z in zip(M[j],M[i])]
    return [r[3] for r in M]
def lower(A,p,n,w):
    W=[(P,sum(a*b for a,b in zip(w,R))) for P,R in exact_paths(A,p,n)];assert min(x for _,x in W)>0
    return sum(float(P)*math.log(x) for P,x in W)/n
def upper(A,p,n,w,eps):
    """dual bound from q=1/W_w. eps given: no shorts, borrowing<=eps (check E[qY]<=1+d at the polytope vertices).
    eps None: any signs, so correct q by an exact linear solve to E[qR^a]=1 for every asset."""
    S=[(P,R,1/sum(a*b for a,b in zip(w,R))) for P,R in exact_paths(A,p,n)];assert min(q for _,_,q in S)>0
    if eps is not None:
        V=[[1,0,0],[-eps,1+eps,0],[-eps,0,1+eps]]
        d=max(sum(P*q*sum(a*b for a,b in zip(v,R)) for P,R,q in S) for v in V)
        return (-sum(float(P)*math.log(q) for P,_,q in S)+math.log(max(d,1)))/n
    # q' = q^2-weighted correction: q'=q(1+sum l_a q R^a)
    M=[[sum(P*q*q*R[a]*R[b] for P,R,q in S) for b in range(3)] for a in range(3)]
    l=solve3(M,[1-sum(P*q*R[a] for P,R,q in S) for a in range(3)])
    Q=[(P,R,q*(1+q*sum(x*y for x,y in zip(l,R)))) for P,R,q in S];assert min(q for _,_,q in Q)>0
    assert all(sum(P*q*R[a] for P,R,q in Q)==1 for a in range(3))
    return -sum(float(P)*math.log(q) for P,_,q in Q)/n
if part in('break','all'):
    fr=lambda w:(lambda a,b:[1-a-b,a,b])(*[F(round(float(x)*10**7),10**7) for x in w])
    A=[[F(1),F(1,10),F(2)],[F(1),F(10),F(1,5)]];p=[F(9,10),F(1,10)];Af=np.array([[.1,2],[10,.2]]);pf=np.array([.9,.1])
    for eps in(F(1),F(1,2)):
        w2=copt(Af,pf,2,float(eps))[1];w3=np.floor(copt(Af,pf,3,float(eps))[1]*1e6)/1e6
        u=upper(A,p,2,fr(w2),eps);l=lower(A,p,3,fr(w3));w=fr(w3);assert min(w[1:])>=0 and -w[0]<=eps
        check(f'borrowing<={eps}, no shorts: n=3 beats n=2',l>u+1e-3,f'g2<={u:.5f} g3>={l:.5f} (+{100*(l/u-1):.1f}%) weights at n=3 {[round(float(x),3) for x in w]}')
    A=[[F(1),F(1,4),F(6,5)],[F(1),F(1,10),F(7,5)],[F(1),F(10),F(2,5)]];p=[F(1,50),F(22,25),F(1,10)]
    Af=np.array([[float(x) for x in r[1:]] for r in A]);pf=np.array([float(x) for x in p])
    u=upper(A,p,2,fr(opt(Af,pf,2)[1]),None);l=lower(A,p,3,fr(opt(Af,pf,3)[1]))
    check('no limit except no ruin: n=3 beats n=2',l>u+1e-3,f'g2<={u:.5f} g3>={l:.5f} (+{100*(l/u-1):.1f}%) weights at n=3 {[round(float(x),3) for x in fr(opt(Af,pf,3)[1])]}')
    for n in(2,3,6):
        for eps in(1.,.1,.001):
            U=200/eps;M=1e4/eps;pb=1e-8*eps*eps
            al=M**(-1/(n-1));be=U/(U-1);amax=max(2,(1+be*U**n)/(1-al**n));C=np.log(5+amax*(M**n+1))   # bound of Theorem 5: any limits on the other assets
            up=n*np.log(U)+np.log(be+2*U**-n)+n*pb*np.log(2)+n*n*pb*pb*C
            a=(1+eps)/M;lo=(1-pb)**(n+1)*((n+1)*np.log(U)+np.log(1+eps-a-eps*U**-(n+1)))+(n+1)*pb*np.log(1-a)
            check(f'construction n={n} borrowing<={eps}',lo/(n+1)>up/n,f'g_n-logU<={up/n-np.log(U):.2e} g_n+1-logU>={lo/(n+1)-np.log(U):.2e}')
    worst=-9;c=0
    for t in range(500):
        k=int(rng.integers(2,5));A2=np.exp(10**rng.uniform(-.7,.6)*rng.normal(size=(k,2)));q=rng.dirichlet(np.ones(k))+1e-4;q/=q.sum();e=rng.choice([.1,.5,1,3])
        o=[copt(A2,q,n,e)[0] for n in(1,2,4)]
        if o[0]<1e-4 or not np.isfinite(o).all():continue
        c+=1;worst=max(worst,(o[1]/2-o[0])/o[0],(o[2]/4-o[1]/2)/o[0])
    check('borrowing limits: n=1 beats 2, 2 beats 4',worst<1e-7,f'max relative rise={worst:.1e} cases={c}')
if part in('risk','all'):
    w,g,ni=mono(.5,60,4)
    check('risk aversion 1/2 monotone',w<1e-9 and g<1e-6 and ni>25,f'{w:.1e} gap<={g:.0e} interior={ni}')
    K=F(7,100);r=[F(100),F(1,100)];E3=sum(1/(1-K+K*a*b*c) for a in r for b in r for c in r)/8
    check('risk aversion 2: n=3 beats n=2, exact',E3**2<F(3,4)**3,f'n=2 <= {-np.log(.75)/2:.4f}, n=3 >= {-np.log(float(E3))/3:.4f}')
    for gam in(-.05,-1,-10):
        s=max(20,40/abs(gam));K=np.exp(-s/2)
        lE=np.logaddexp.reduce([np.log(c/8)+gam*np.logaddexp(np.log1p(-K),np.log(K)+z*s) for c,z in((1,3),(3,1),(3,-1),(1,-3))])
        check(f'risk aversion {1-gam} construction',lE/gam/3>np.log(.75)/gam/2)
if part in('stakes','all'):
    worst=-9;c=0;N=6
    for t in range(1500):
        d,k=int(rng.integers(1,4)),int(rng.integers(2,5));X=rng.normal(size=(k,d))*10**rng.uniform(-1,1,size=(k,1));p=rng.dirichlet(np.ones(k))+1e-5;p/=p.sum()
        x=X@rng.normal(size=d);m=x.min()
        x=x*(rng.uniform(.01,.999)/N/-m if m<0 else rng.uniform(.01,3)/x.max())   # stake scaled to avoid ruin over N rounds
        gam=rng.choice([-30.,-3.,-1.,-.1,0.,.3,.9]);v=[]
        for n in range(1,N+1):
            P,E=types(p[:0].sum()+np.exp(x)[:,None],p,n);W=1+np.log(E[:,0])
            v.append(((P*np.log(W)).sum() if gam==0 else np.log((P*W**gam).sum())/gam))
        v=np.array([0.]+v);c+=1;worst=max(worst,(np.diff(v,2)/(np.abs(v).max()+1e-12)).max())
    check('fixed stakes: total certainty-equivalent growth concave in n, any exponent',worst<1e-8,f'max second difference={worst:.1e} cases={c}')
    def coin(n,p=.6):   # even-money coin, stake f of starting wealth each round, resized every n rounds
        k=np.arange(n+1);P=np.array([math.comb(n,i)*p**i*(1-p)**(n-i) for i in k]);f=np.linspace(0,1/n,20001)[:-1]
        return max((P[:,None]*np.log1p(np.outer(2*k-n,f))).sum(0))/n
    g=[coin(n) for n in range(1,7)];check('coin p=.6, fixed stakes: strictly falling',all(a>b for a,b in zip(g,g[1:])),np.round(g,5))
if part in('crash','all'):
    from signed import law
    from crash import opt2
    def bounds(A,p,n,eps):   # lower and dual upper bound on g_n (no shorts, borrowing<=eps), 2 outcomes
        P,R=law(A,p,n);X=R-1
        w=np.array(opt2(A[0,1],A[1,1],A[0,0],A[1,0],p[1],n,eps)[1:])
        for _ in range(60):                       # damped Newton polish while the borrowing limit is slack
            Y=X/(1+X@w)[:,None];sc=np.abs(Y).max(0);Y=Y/sc;g=P@Y;H=(Y*P[:,None]).T@Y;d=np.linalg.solve(H,g)/sc;t=1.
            while t>1e-9 and ((1+X@(w+t*d)).min()<=0 or (w+t*d).min()<0 or (w+t*d).sum()>1+eps or P@np.log(1+X@(w+t*d))<P@np.log(1+X@w)):t/=2
            if t<=1e-9:break
            w=w+t*d
        if w.sum()>1+eps-1e-3:                    # limit binding: 1-D concave search along a+b=1+eps, a on a log scale
            f=lambda z:(lambda W:P@np.log(W) if W.min()>0 else -np.inf)(1+X@np.array([np.exp(z),1+eps-np.exp(z)]))
            z=np.linspace(-28,np.log(1+eps)-1e-9,2001);c=z[int(np.argmax([f(t) for t in z]))];h=z[1]-z[0];lo_,hi_=c-h,c+h
            for _ in range(80):
                m1,m2=lo_+(hi_-lo_)*.382,lo_+(hi_-lo_)*.618
                if f(m1)<f(m2):lo_=m1
                else:hi_=m2
            z=(lo_+hi_)/2;v=np.array([np.exp(z),1+eps-np.exp(z)])
            if f(z)>P@np.log(1+X@w):w=v
        W=1+X@w;assert W.min()>0 and w.min()>=0 and w.sum()<=1+eps
        k=(P/W)@R;k0=(P/W).sum();d=max(k0,(1+eps)*k[0]-eps*k0,(1+eps)*k[1]-eps*k0)
        lo=P@np.log(W);return lo/n,(lo+np.log(max(d,1)))/n,w
    u,D,M,pc,eps=1.02,.6,100.,1e-4,3.;al=M**(-1/7);A2=np.array([[al,u],[M,D]]);q=np.array([1-pc,pc])
    b={n:bounds(A2,q,n,eps) for n in range(5,13)};gap=max(z[1]-z[0] for z in b.values())
    check('rare crash: strictly rising from n=6 to n=10',all(b[n+1][0]>b[n][1] for n in range(6,10)),'g/log u: '+' '.join(f'{n}:{z[0]/np.log(u):.4f}' for n,z in b.items())+'  gaps '+' '.join(f'{n}:{z[1]-z[0]:.0e}' for n,z in b.items())+f', rise {100*(b[10][0]/b[6][1]-1):.2f}%')
    # 20% crash, exact: every probability, payoff and weight is rational; only the final logarithms are floating point
    u,D,al,M,pc=F(51,50),F(4,5),F(1,10),F(1000),F(1,10000);res={}
    for n in(8,9,10):
        _,_,w=bounds(np.array([[.1,1.02],[1000.,.8]]),q,n,3.);a_,b_=(F(int(float(x)*10**15),10**15) for x in w)
        T=[(math.comb(n,j)*pc**j*(1-pc)**(n-j),al**(n-j)*M**j,u**(n-j)*D**j) for j in range(n+1)]
        W=[1+a_*(A-1)+b_*(B-1) for _,A,B in T];assert min(W)>0 and a_>=0 and b_>=0 and a_+b_<=4 and sum(t[0] for t in T)==1
        k0=sum(t[0]/z for t,z in zip(T,W));kA=sum(t[0]*t[1]/z for t,z in zip(T,W));kB=sum(t[0]*t[2]/z for t,z in zip(T,W))
        lo=sum(float(t[0])*math.log(z) for t,z in zip(T,W))/n;res[n]=(lo,lo+math.log(max(k0,4*kA-3*k0,4*kB-3*k0,F(1)))/n)
    check('crash loss 20%: rising from n=8 to n=10, rational certificate',res[9][0]>res[8][1] and res[10][0]>res[9][1],' '.join(f'{n}:[{x[0]:.6f},{x[1]:.6f}]' for n,x in res.items())+f' rise {100*(res[10][0]/res[8][1]-1):.2f}%')
    r=.01;y=np.arange(1,40);x=.4*np.exp(r*(y-1));Fn=((y-1)*r+np.log(np.exp(r)-.4)-np.log(1-x))/y
    check('limit formula F increasing and equal to (1/n)log(1+b_n(u^n-1))',(np.diff(Fn)>0).all() and np.allclose(Fn,np.log(1+(np.exp(r*y)-1)/(1-x))/y))
sys.exit(1 if fails else 0)
