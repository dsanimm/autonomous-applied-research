from core import *
from scipy.optimize import minimize_scalar, minimize
def minnoise(mats,n0,ns,T0,Ns,ab=0.37,af=0.05-pi/2,lo=0.02,hi=0.95):
    """exact minimum noise: for each winding class N, max over lam of a valid lower bound; returns list"""
    L0=acosh(T0**-.5); res=[]
    for N in Ns:
        def f(l):
            e=Env(mats,l); A,b,B,a=best_period(e,n0,ns,ab,af); return (L0-N*e.G-A+B)/l
        xs=np.linspace(lo,hi,60); ys=[f(x) for x in xs]; i=int(np.argmax(ys))
        r=minimize_scalar(lambda l:-f(l),bounds=(xs[max(i-1,0)],xs[min(i+1,59)]),method='bounded',options=dict(xatol=1e-13))
        l=r.x; e=Env(mats,l); A,b,B,a=best_period(e,n0,ns,ab,af)
        d=design(e,a,b+N*pi); ph=sum(mats[j][1]*x for j,x in d); T=trans([(mats[j][0],x) for j,x in d],n0,ns)
        res.append((-r.fun,N,l,ph,T,d))
    return res
if __name__=='__main__':
    nH,nL,ns,n0,gam=2.10,1.45,1.45,1.0,9.5; mats=[(nL,1.0),(nH,gam)]
    ls=lam_star(mats); e=Env(mats,ls); Ab,b,Bb,a=best_period(e,n0,ns,-pi/2); S=Ab-Bb
    for T0,Nc in ((6e-3,9),(1e-4,15),(6e-5,16),(1e-5,19),(6e-6,20),(5e-6,20)):
        R=sorted(minnoise(mats,n0,ns,T0,range(Nc-2,Nc+4)))
        print('T0',T0,'envelope bound',(acosh(T0**-.5)-S)/ls)
        for r in R[:3]: print('   bound_N %.7f N=%d lam %.5f design phi %.7f T %.6e layers %d'%(r[0],r[1],r[2],r[3],r[4],len(r[5])), [(j,round(float(x),5)) for j,x in r[5][:3]],[(j,round(float(x),5)) for j,x in r[5][-2:]])
    # conjectured line
    def line(ph,ge): return 4/nL*np.exp(-(2*nH+8*nL*nH*ph)/(nL*ge+nH)*log(nH/nL))
    print('N phi T_design line7.9/T line7.95/T line7.85/T')
    for N in range(2,27):
        d=design(e,a,b+N*pi); ph=sum(mats[j][1]*x for j,x in d); T=trans([(mats[j][0],x) for j,x in d],n0,ns)
        print(N,round(ph,4),'%.4e'%T,*['%.4f'%(line(ph,g_)/T) for g_ in (7.9,7.95,7.85,7.983443)])
