"""MAP/M/s/0: exact finite-s solution, limit from the left Perron vector of G, and the conjectured value."""
import numpy as np, scipy.linalg as sl
I=np.eye
def statpi(Q):
    m=len(Q); A=np.vstack([Q.T,np.ones(m)]); return np.linalg.lstsq(A,np.r_[np.zeros(m),1],rcond=None)[0]
def normalize(D0,D1):
    """rescale time so that the stationary arrival rate is 1"""
    lam=statpi(D0+D1)@D1.sum(1); return D0/lam,D1/lam
def Gmat(D0,D1,gam):
    """minimal solution of D1+(D0-gam)G+gam G^2=0 from the m-1 smallest roots z of det[D1+z(D0-gam)+gam z^2]
    (ordered QZ of the companion pencil) and the dominant pair; at gam=1 that pair is (1, vector of ones), a double root"""
    m=len(D0); O=np.zeros((m,m)); A=np.block([[O,I(m)],[-D1,gam*I(m)-D0]]); B=np.block([[I(m),O],[O,gam*I(m)]])
    w=sl.eigvals(A,B); mod=np.sort(abs(w)); 
    V=np.zeros((m,0)); S=np.zeros((0,0)); cut=(mod[m-2]+mod[m-1])/2 if m>1 else 0
    if m>1:
        AA,BB,al,be,_,Z=sl.ordqz(A,B,sort=lambda a,b: abs(a)<cut*abs(b),output='complex')
        V=Z[:m,:m-1]; S=np.linalg.solve(BB[:m-1,:m-1],AA[:m-1,:m-1])
    if abs(gam-1)<1e-12 or gam<1: eta,v=1.0,np.ones((m,1))
    else:
        eta=w[np.argsort(abs(w))[m-1]].real; v=sl.null_space(D1+eta*(D0-gam*I(m))+gam*eta*eta*I(m),rcond=1e-9)[:,:1]
    W=np.hstack([V,v]); J=np.zeros((m,m),complex); J[:m-1,:m-1]=S; J[-1,-1]=eta
    G=(W@J@np.linalg.inv(W)).real
    g=np.linalg.inv(W)[-1].real; return G,g/g.sum(),eta
def limit(D0,D1,gam=1.0):
    """limit of B_C/B_T when (total service rate at full)/(arrival rate)=gam; also law of phase g at a blocked arrival, eta"""
    m=len(D0); G,g,eta=Gmat(D0,D1,gam)
    x0=g@np.linalg.inv(gam*I(m)-D0-gam*G); q=x0/x0.sum()
    return q@D1.sum(1), g, q, eta
def conj(D0,D1,gam=1.0):
    """gam * transform at gam of the expected number of arrivals in (0,t] after an arbitrary arrival"""
    m=len(D0); p=statpi(D0+D1)@D1; p=p/p.sum()
    return gam*(p@np.linalg.solve(gam*I(m)-D0-D1,D1.sum(1)))
def finite(D0,D1,s,alpha):
    """exact B_C,B_T,B_C/B_T, by block elimination upward from level 0 (k busy servers, rate k/alpha down).
    pi_k = pi_{k+1} R_k with R_k = ((k+1)/alpha) * (-(D0 - k/alpha) - R_{k-1} D1 )^{-1}; all terms positive."""
    m=len(D0); mu=1/alpha; R=np.zeros((m,m)); Rs=[]
    for k in range(s):
        R=(k+1)*mu*np.linalg.inv(k*mu*I(m)-D0-R@D1); Rs.append(R)
    A=D0+D1-s*mu*I(m)+R@D1
    q=statpi(A); q=q/q.sum(); v=q; tot=1.0
    for k in range(s-1,-1,-1):
        v=v@Rs[k]; tot+=v.sum()
        if not np.isfinite(tot): raise OverflowError
    br=q@D1.sum(1); return br/tot,1/tot,br
def mmpp(Q,lam): L=np.diag(lam).astype(float); return Q-L,L
def mmpp2(a,b,r):
    """critical two-state MMPP with mean rate 1: rates a>1>b>=0, total switching rate r"""
    r1=r*(a-1)/(a-b); r2=r*(1-b)/(a-b); return mmpp(np.array([[-r1,r1],[r2,-r2]]),[a,b])
def closed2(a,b,r):
    t=a+b+r; z=2*a*b/(t+np.sqrt(t*t-4*a*b)); c=(a-1)*(1-b); return 1+c/(1+r-z),1+c/(1+r),z
def superpose(A,B):
    (A0,A1),(B0,B1)=A,B; n,m=len(A0),len(B0); return np.kron(A0,I(m))+np.kron(I(n),B0),np.kron(A1,I(m))+np.kron(I(n),B1)
def ph_renewal(a,T):
    a=np.array(a,float);T=np.array(T,float);return T,np.outer(-T.sum(1),a)
