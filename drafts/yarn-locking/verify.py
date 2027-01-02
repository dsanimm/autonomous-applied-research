"""Re-checks: (1) identities behind Theorem 1; (2) free-pattern linear programs; (3) a random instance with
solver-independent primal and dual certificates; (4) the Theorem 3 bound. Exits 1 on failure."""
import sys
from yarn import *
import highspy, fixedm
from scipy.special import dawsn
from scipy.optimize import brentq
from scipy.integrate import quad
ok=True
def check(name,c,info=""):
    global ok; ok&=bool(c); print("PASS" if c else "FAIL",name,info,flush=True)
x0=brentq(lambda x:2*x*dawsn(x)-1,.5,1.5); L=4*x0*x0
W=lambda s:-quad(lambda y:np.exp(L*y*y),0,s-.5)[0]
g=lambda s:np.exp(L*(s-.5)**2); T0=lambda s:1-2*x0*(2*s-1)*dawsn(x0*(2*s-1))
e1=max(abs(quad(lambda t:abs(W(s)-W(t)),0,1,points=[s],limit=200)[0]-g(s)/L) for s in np.linspace(.01,.99,15))
h=1e-5
e2=max(abs((T0(s+h)-T0(s-h))/2/h-L*((1-2*s)*T0(s)+quad(T0,s,1)[0]-quad(T0,0,s)[0])) for s in np.linspace(.01,.99,15))
check("dual identity (2)",e1<1e-7,"err %.1e"%e1); check("primal identity (4)",e2<1e-7,"err %.1e, L=%.5f 2L=%.5f"%(e2,L,2*L))
# (2) one fibre type, transfer between every pair of cells free
def free_pattern(G):
    a,b=np.triu_indices(G,1); K=a.size;k=np.arange(K)
    D=sp.diags([np.ones(G-1),-np.ones(G-1)],[0,-1],shape=(G,G-1)).tocsr(); C=abs(D)*.5
    F=sp.csr_matrix((np.r_[np.ones(K),-np.ones(K)],(np.r_[a,b],np.r_[k,k])),(G,K))
    S=(D,F/1.,C[a]+C[b])
    def f(x):  # cap (Ne/2)(T+T'); transfer g=G*G*flow
        n=G-1; lam=x/2; one=sp.csr_matrix(-np.ones((K,1)));I=sp.identity(K)
        Aub=sp.vstack([sp.hstack([-lam*S[2],I,one]),sp.hstack([-lam*S[2],-I,one])])
        Aeq=sp.vstack([sp.hstack([G*D,-F/G,sp.csr_matrix((G,1))]),sp.csr_matrix(np.r_[np.ones(n)/n,np.zeros(K+1)][None])])
        r=linprog(np.r_[np.zeros(n+K),1.],A_ub=Aub,b_ub=np.zeros(2*K),A_eq=Aeq,b_eq=np.r_[np.zeros(G),1.],bounds=[(0,None)]*n+[(None,None)]*(K+1),method="highs-ds")
        return r.x[-1]-1e-8
    return brentq(f,5,9,xtol=1e-4)
v=[free_pattern(G) for G in (10,20,40)]; ex=v[2]+(v[2]-v[1])/3
check("free-pattern LP -> 8 x0^2",abs(ex-2*L)<.01,"G=10,20,40: %.4f %.4f %.4f, extrapolated %.4f"%(*v,ex))
# (3) random instance
m,r,N=20,1,40; rng=np.random.default_rng(5); I,A,J,B,z,off=build(m,r,N,.2,rng); M=matrices(I,A,J,B,N,m*r)
c=threshold(M,z,N); d,e,cap=M; K=I.size
_,T=excess(M,z,1.03*c/N,N); viol=max((abs(d@T)-1.03*c/N*z*(cap@T)).max(),abs((d+e)@T).max(),-T.min())
check("state just above instance threshold",viol<1e-4 and abs(T.mean()-1)<1e-3,"N mu=%.3f, max violation %.1e at mean tension 1"%(1.03*c,viol))
# dual: weights w (one per pin) with w_a-w_{a+1} >= (C_a+C_{a+1})/2 at every interior element
def dual(eps):
    nf=m*r; P=nf*N; x=I*N+A-1; y=J*N+B-1; el=np.array([f*N+a for f in range(nf) for a in range(N-1)]); E=el.size;q=np.arange(E)
    Dw=sp.csr_matrix((np.r_[np.ones(E),-np.ones(E)],(np.r_[q,q],np.r_[el,el+1])),(E,P))
    k=np.arange(K); cost=sp.csr_matrix((eps*z/2,(y,k)),(P,K)); Cel=cost[el]+cost[el+1]
    Df=sp.csr_matrix((np.r_[np.ones(K),-np.ones(K)],(np.r_[k,k],np.r_[x,y])),(K,P)); Id=sp.identity(K)
    Aub=sp.vstack([sp.hstack([-Dw,Cel,sp.csr_matrix(np.ones((E,1)))]),sp.hstack([Df,-Id,sp.csr_matrix((K,1))]),sp.hstack([-Df,-Id,sp.csr_matrix((K,1))])])
    s=linprog(np.r_[np.zeros(P+K),-1.],A_ub=Aub,b_ub=np.zeros(E+2*K),bounds=[(-1,1)]*P+[(0,None)]*K+[(None,None)],method="highs")
    w=s.x[:P]; return (Dw@w-Cel@abs(Df@w)).min()
marg=dual(.97*c/N)
check("weights forbidding tension just below",marg>1e-9,"N mu=%.3f, smallest margin %.2e recomputed from w alone"%(.97*c,marg))
# (4) Theorem 3 bound
bad=0;rat=[]
for s in range(6):
    m,r,N=4,1,30; rng=np.random.default_rng([77,s]); I,A,J,B,z,off=build(m,r,N,0.,rng)
    pos=np.array([[(c-o)%N for c in range(N)] for o in off]); D=np.minimum(pos,N-pos).sum(0).min()
    t=threshold(matrices(I,A,J,B,N,m),z,N); b=N/D if D else np.inf; bad+=t<b-.1; rat.append("%.2f>=%.2f"%(t,b))
check("Theorem 3 bound",bad==0," ".join(rat))
sys.exit(0 if ok else 1)
