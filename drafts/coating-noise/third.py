from core import *
from scipy.optimize import minimize_scalar, minimize
nL,nH,gam=1.45,2.10,9.5; M=[(nL,1.0),(nH,gam)]; ls=lam_star(M); e=Env(M,ls)
def crit(n):
    """break-even cost per unit thickness c: sup_theta of (2pi/lam)[(n^2-1)sc - g_env (s^2+n^2c^2)]"""
    def f(th):
        ge=max(g(*m,ls,th) for m in M); return TP/ls*((n*n-1)*sin(th)*cos(th)-ge*(sin(th)**2+n*n*cos(th)**2))
    th=np.linspace(-pi/2,pi/2,1801); v=[f(x) for x in th]; i=int(np.argmax(v))
    r=minimize_scalar(lambda x:-f(x),bounds=(th[max(i-1,0)],th[min(i+1,1800)]),method='bounded',options=dict(xatol=1e-13)); return max(-r.fun,v[i]),r.x
def swap(n,role):
    """cost at which binary with X replacing H (or L) matches the rate"""
    oth=(nL,1.0) if role=='H' else (nH,gam)
    f=lambda c: lam_star([oth,(n,c)])-ls
    return brentq(f,1e-4,400) if f(1e-4)>0 else float('nan')
def cellrate(ix,cs,d):
    X=np.eye(2)
    for n,x in zip(ix,d):
        p=TP*n*x; X=X@np.array([[cos(p),sin(p)/n],[-n*sin(p),cos(p)]])
    t=abs(np.trace(X))/2; return 2*acosh(t)/np.dot(cs,d) if t>1 else 0
if __name__=='__main__':
    print('k',2*ls); print('n  c_crit(third)  swapH  swapL')
    for n in (1.0,1.2,1.3,1.6,1.75,1.88,2.0,2.2,2.5,3.0,3.5):
        c,th=crit(n); sH=swap(n,'H') if n>1.5 else float('nan'); sL=swap(n,'L') if n<2.0 else float('nan')
        # independent check by direct cell optimisation with c 2% below / above
        out=[]
        for fac in (.97,1.03):
            best=0
            for order in ((1.45,n,2.1),(1.45,2.1,n),(1.45,n,1.45,2.1),(2.1,n,2.1,1.45)):
                cs=[1. if x==1.45 else (fac*c if x==n else gam) for x in order]
                if n in (1.45,2.1): continue
                for s0 in (.01,.04,.1):
                    x0=np.array([.233 if x==1.45 else (s0 if x==n else .074) for x in order])
                    x0=x0/np.array([order.count(x) for x in order])
                    r=minimize(lambda y:-cellrate(order,cs,y*y),np.sqrt(x0),method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-13,maxiter=2500)); best=max(best,-r.fun)
            out.append(best/(2*ls)-1)
        print(n,'%.4f'%c,'%.4f %.4f'%(sH,sL),'rate gain at 0.97c, 1.03c: %.2e %.2e'%tuple(out),'env gain %.2e'%(lam_star(M+[(n,.97*c)])/ls-1))

    # gain when both binaries are no better than L/H: cost just above max(swap)
    for n,c in ((1.6,1.0),(1.6,1.5),(1.75,3.),(1.75,4.),(1.88,6.),(2.5,16.),(3.5,34.)):
        E3=Env(M+[(n,c)],lam_star(M+[(n,c)])); print(n,c,'ternary k/k2 %.5f'%(E3.lam/ls),'X/L %.5f'%(lam_star([(nL,1.),(n,c)])/ls),'X/H %.5f'%(lam_star([(nH,gam),(n,c)])/ls),'order',[s_[2] for s_ in E3.seg])
