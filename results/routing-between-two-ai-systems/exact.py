"""Finite-sample valid statistics and the targeted-rerun certificate. Replaces core.lcb (delta method), which is invalid near zero counts.
One-run counts: a=both solve, b=only system 2, c=only system 1, d=neither."""
from core import *
from scipy.special import gammaln,logsumexp
from scipy.stats import beta,binom
def p_zero(a,b,d):
    """Exact p-value of H0: P(b)^2 <= P(a)P(d), items iid. Given a+b+d and 2a+b the law of b has weights psi^(b/2)/(a!b!d!), psi=P(b)^2/(P(a)P(d));
    psi=1 is the boundary and the upper tail increases with psi, so the test is exact."""
    a,b,d=int(a),int(b),int(d); m=min(a,d); lo=b%2; B=np.arange(lo,b+2*m+1,2); A=a+(b-B)//2; D=d+(b-B)//2
    w=-(gammaln(A+1)+gammaln(B+1)+gammaln(D+1)); return float(np.exp(logsumexp(w[B>=b])-logsumexp(w)))
def p_gain(a,b,c,d):
    """H0: true gain can be 0, i.e. min(P(b),P(c))^2 <= P(a)P(d): union of two nulls, so the larger p-value is valid."""
    return max(p_zero(a,b,d),p_zero(a,c,d))
def cp_lower(a,b,c,d,alpha):
    """Simultaneous Clopper-Pearson (alpha/4 per cell) lower limit for min(P(b),P(c))-sqrt(P(a)P(d)), items iid."""
    n=a+b+c+d; L=lambda k:beta.ppf(alpha/4,k,n-k+1) if k else 0.; U=lambda k:beta.ppf(1-alpha/4,k+1,n-k) if k<n else 1.
    return max(0.,min(L(b),L(c))-np.sqrt(U(a)*U(d)))
def p_rerun(up,down):
    """Sign test on fresh paired reruns of items chosen earlier. H0: the challenger is no better on any of them."""
    return float(binom.sf(up-1,up+down,.5))
def reruns_needed(s,delta,alpha=.05,power=.8):
    """Paired reruns per item so that a Hoeffding test on s items with mean advantage delta has level alpha and at least this power."""
    return 2*(np.sqrt(np.log(1/alpha))+np.sqrt(np.log(1/(1-power))))**2/(s*delta**2)
_K=1000;_X=np.linspace(0,1,_K+1);_G=np.linspace(0,1,61);_LP=None
def two_run_certificate(p1,p2):
    """Lower limit on the gain given the exact two-run law, valid for every law on [0,1]^2 (no grid restriction): polynomial of degree 2 in each rate,
    fitted by an LP dual, then lowered by a rigorous bound on its excess over the gain (lattice maximum plus second-derivative term)."""
    from scipy.optimize import linprog
    global _LP
    if p1.mean()<p2.mean(): p1,p2=p2,p1
    if _LP is None:
        x,y=[z.ravel() for z in np.meshgrid(_G,_G,indexing="ij")];_LP=np.array([x**i*y**j for i in range(3) for j in range(3)]),np.maximum(y-x,0)
    b=np.array([(p1**i*p2**j).mean() for i in range(3) for j in range(3)]);q=linprog(_LP[1],A_eq=_LP[0],b_eq=b,method="highs")
    C=q.eqlin.marginals.reshape(3,3);V=np.array([_X**k for k in range(3)])
    ex=((V.T@C@V)-np.maximum(_X[None,:]-_X[:,None],0)).max()
    # on each lattice triangle (cut along x=y) the gain is linear; |interpolation error| <= h^2/8*(|Pxx|+|Pyy|+2|Pxy|)
    h2=2*abs(C[2]).sum()+2*abs(C[:,2]).sum()+2*sum(i*j*abs(C[i,j]) for i in(1,2) for j in(1,2))
    return float(C.ravel()@b-max(ex,0)-h2/(8*_K**2)-1e-10)
