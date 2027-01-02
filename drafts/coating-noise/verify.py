"""Checks README.md and proof.md. ~1 min, 1 thread. Exits 1 on failure."""
import sys
from front import *
from adv import T_grad
import third
nH,nL,ns,n0,gam=2.10,1.45,1.45,1.0,9.5; mats=[(nL,1.0),(nH,gam)]; ok=True
def chk(name,c,info=''):
    global ok; ok&=bool(c); print('PASS' if c else 'FAIL',name,info)
ls=lam_star(mats); e=Env(mats,ls); k=2*ls; A,b,B,a=best_period(e,n0,ns,.37,.05-pi/2); S=A-B
# 1 rate = best doublet, by independent trace maximisation
def rate(v):
    c=third.cellrate((nL,nH),(1.,gam),np.abs(v)); return -c
r=min((minimize(rate,x0,method='Nelder-Mead',options=dict(xatol=1e-11,fatol=1e-15)) for x0 in ([.2,.08],[.172,.119],[.25,.05])),key=lambda r:r.fun)
chk('k equals best doublet rate',abs(-r.fun-k)<1e-9,'k=%.6f doublet %s n.z sum %.4f'%(k,np.round(r.x,5),nL*r.x[0]+nH*r.x[1]))
# closed form for costs gamma>1, =1, <1 (proof section 1): switch equation, and decay rate of the doublet
for g_ in (9.5,1.,.3):
    l=lam_star([(nL,1.),(nH,g_)]); mu=l/TP; at=atan
    if g_==1: dH=pi/2+at(mu/nH); dL=pi/2-at(mu/nL); lhs=.5*log((mu*mu+nH**2)/(mu*mu+nL**2))
    else:
        t1,t2=sorted(np.roots([mu*(g_-1),nL**2-nH**2,mu*(g_*nL**2-nH**2)]).real); p,q=(nH,nL) if g_>1 else (nL,nH)   # p between the roots
        din=at(t2/p)-at(t1/p); out=pi-at(t2/q)+at(t1/q); dH,dL=(din,out) if g_>1 else (out,din)
        lhs=.5*log((t2**2+q*q)*(t1**2+p*p)/((t1**2+q*q)*(t2**2+p*p)))
    chk('closed form at cost ratio %g'%g_,min(dH,dL)>0 and abs(lhs-mu*(g_*dH/nH+dL/nL))<1e-10 and abs(third.cellrate((nL,nH),(1.,g_),(dL/TP/nL,dH/TP/nH))-2*l)<1e-9,'lam* %.6f'%l)
# potential extrema by dense scan
fa,fb=e.ends(n0,ns); th=np.linspace(0,pi,40001); chk('S from closed-form candidates = dense scan',abs(max(map(fa,th))-min(map(fb,th))-S)<1e-7,'S=%.6f 4e^-2S=%.4f'%(S,4*np.exp(-2*S)))
# 2 inequality on random stacks (also other parameters)
rng=np.random.default_rng(7); worst=9
for p in [(2.1,1.45,1.45,1.,9.5)]*3+[(3.5,1.45,1.45,1.,2.),(2.1,1.45,3.5,1.,.3),(1.46,1.45,1.45,1.,1.),(2.1,1.0,1.45,1.7,40.)]:
    M=[(p[1],1.),(p[0],p[4])]; l=lam_star(M); E_=Env(M,l); q=best_period(E_,p[3],p[2],.37); s=q[0]-q[2]
    for _ in range(3000):
        m=rng.integers(1,45); nn=np.where((np.arange(m)+rng.integers(2))%2,p[0],p[1]); c=np.where(nn==p[1],1.,p[4]); d=rng.uniform(0,.5,m)/nn*rng.choice([.2,.5,.7,1.])
        if rng.random()<.5: d=np.where(nn==p[1],.25,.2)/nn*(1+.3*rng.normal(size=m)).clip(0)
        T=trans(list(zip(nn,d)),p[3],p[2]); worst=min(worst,l*(c@d)+s-acosh(max(1,T**-.5)))
chk('T >= sech^2(lam phi+S) on 21000 stacks',worst>-1e-7,'min slack %.2e'%worst)
# 3 equality family and conjectured line
line=lambda ph,ge: 4/nL*np.exp(-(2*nH+8*nL*nH*ph)/(nL*ge+nH)*log(nH/nL)); R={}
for N in range(0,27):
    d=design(e,a,b+N*pi); ph=sum(mats[j][1]*x for j,x in d); T=trans([(mats[j][0],x) for j,x in d],n0,ns); R[N]=(ph,T)
    if abs(T*cosh(ls*ph+S)**2-1)>1e-8: chk('equality N=%d'%N,False)
chk('bound attained by designs N=0..26',True,'phi_N step %.5f'%(R[1][0]-R[0][0]))
ph,T=R[5]; chk('fitted line above an actual design for every ge in [7.85,7.95]',all(line(ph,x)>T for x in np.linspace(7.85,7.95,11)),'phi %.4f T %.5f line(7.9) %.5f'%(ph,T,line(ph,7.9)))
print('   N=5 design d/lambda0:',[('LH'[j],round(float(x),4)) for j,x in design(e,a,b+5*pi)])
env=lambda ph:1/cosh(ls*ph+S)**2
rd=[(nL,.0247)]+[(nH,.0741),(nL,.2330)]*5+[(nH,.0696)]; pr=sum(d_*(gam if n_==nH else 1) for n_,d_ in rd); chk('the same stack with printed (rounded) thicknesses',trans(rd,n0,ns)<line(pr,7.9),'phi %.5f T %.5f line %.5f'%(pr,trans(rd,n0,ns),line(pr,7.9)))
x=brentq(lambda p:line(p,7.9)/env(p)-1,4,12); print('   7.9 line crosses the proved bound at phi=%.4f T=%.6f; at T=6e-6 noise %.4f'%(x,env(x),brentq(lambda p:line(p,7.9)-6e-6,10,30)))
slope=lambda g_:8*nL*nH*log(nH/nL)/(nL*g_+nH); ge=(8*nL*nH*log(nH/nL)/k-nH)/nL
print('   slope(7.9)=%.5f k=%.5f quarter-wave %.5f matching ge=%.9f'%(slope(7.9),k,slope(9.5),ge)); chk('ge with right slope violated at N=26',line(R[26][0],ge)>R[26][1],'ratio %.4f'%(line(R[26][0],ge)/R[26][1]))
# 4 exact minima
for T0,Nc,pub in ((6e-3,9,9.1054),(1e-4,16,15.300),(6e-5,16,16.076),(1e-5,19,18.786),(6e-6,20,19.560)):
    Q=minnoise(mats,n0,ns,T0,(Nc-1,Nc,Nc+1)); q=min(Q); 
    chk('exact minimum T0=%g'%T0,abs(q[0]-q[3])<1e-5 and abs(q[4]/T0-1)<1e-5 and q[1]==Nc,'noise %.4f (published %.4f) envelope %.4f; neighbours lam on right side of lam*: %s'%(q[0],pub,(acosh(T0**-.5)-S)/ls,Q[0][2]<ls<Q[2][2]))
q=min(minnoise(mats,n0,ns,6e-6,(20,))); print('   6 ppm layers:',len(q[5]),[('LH'[j],round(float(x),4)) for j,x in q[5][:4]],'... last',[('LH'[j],round(float(x),4)) for j,x in q[5][-2:]])
qw=18*gam/(4*nH)+17/(4*nL); print('   quarter-wave NL=35 noise %.4f T %.3e; reduction %.2f%%'%(qw,trans([(nH,.25/nH) if i%2==0 else (nL,.25/nL) for i in range(35)],1,ns),100*(1-q[0]/qw)))
# 5 third material
for n in (1.2,1.75,3.0):
    c,_=third.crit(n); mu=ls/TP; t=np.tan(np.linspace(-pi/2+1e-4,pi/2-1e-4,200001)); v=np.minimum(*[cj+(n*n-nj*nj)*(t/mu+cj)/(t*t+nj*nj) for nj,cj in mats]).max()
    up=lam_star(mats+[(n,c*.99)])/ls-1; dn=lam_star(mats+[(n,c*1.0001)])/ls-1
    chk('third-material threshold n=%g'%n,abs(v-c)<1e-5*c and up>1e-6 and abs(dn)<1e-12,'c=%.4f'%c)
M3=mats+[(1.75,3.)]; d=third.cellrate((nL,1.75,nH,1.75),(1.,3.,gam,3.),np.ones(4))
r=min((minimize(lambda y:-third.cellrate((nL,1.75,nH,1.75),(1.,3.,gam,3.),y*y),np.sqrt([.2,s,.05,s]),method='Nelder-Mead',options=dict(xatol=1e-10,fatol=1e-14,maxiter=6000,maxfev=6000)) for s in (.02,.05)),key=lambda r:r.fun)
k3=2*lam_star(M3); chk('ternary example n=1.75,c=3',abs(-r.fun-k3)<1e-6,'k3/k=%.4f cell L,X,H,X %s; X/L alone %.4f X/H alone %.4f'%(k3/k,np.round(r.x**2,4),lam_star([mats[0],M3[2]])/ls,lam_star([mats[1],M3[2]])/ls))
q3=min(minnoise(M3,n0,ns,6e-6,range(16,24))); qx=min(minnoise([mats[0],M3[2]],n0,ns,6e-6,range(26,46))); print('   6 ppm: ternary %.4f (design %.4f, T %.3e) vs L/H %.4f vs X/L %.4f'%(q3[0],q3[3],q3[4],q[0],qx[0]))
sys.exit(0 if ok else 1)
