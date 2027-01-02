from kern import *
from scipy.linalg import lapack
ok=lambda K:lapack.dpotrf(K,lower=1)[1]==0
def S(f,z,U):
    n=.468;x=172*f*(z/10)**(2/3)*(U/10)**-.75;return 320*(U/10)**2*(z/10)**.45/(1+x**n)**(5/(3*n))
for n,side,lo,U,T in((25,240,30,10,3600),(25,240,30,20,3600),(29,140,20,15,3600),(32,250,6.38,17.94,3800),(41,138,21,16.86,3600)):
    y,z=pts(n,side,lo);R=side/2;zc=(z-lo-R)/R;d=(y**2+(zc*R)**2<=R*R*1.0001)*1.;d/=d.sum();W=np.array([d,d*zc,d*y/R])
    k0=next(k for k in range(1,300) if ok(coh(y,z,k/T,U)));K0=coh(y,z,k0/T,U)
    # only the 29 bins after the first usable one are probed for later failures; bins above k0 are used unchanged
    last=max([k for k in range(k0,k0+30) if not ok(coh(y,z,k/T,U))],default=None)
    lowb=0;tot=0;lm=[];ch=[]
    for k in range(1,int(.1*T)+1):
        f=k/T;K=coh(y,z,f,U);X=W*np.sqrt(S(f,z,U));P=repl(y,z,f,U)
        if k<=k0:C,w=clip(K);lm.append(w[0]);ch.append(abs(C-K).max());Km=K0
        else:C=Km=K
        q=np.array([[x@M@x for M in(K,C,P,Km)] for x in X])/T;tot=tot+q
        if k<=k0:lowb=lowb+q
    print(n,side,lo,U,'k0',k0,'f %.4f'%(k0/T),'later failing',last,'lmin %.4f at %d'%(min(lm),np.argmin(lm)+1),'maxclip %.4f'%max(ch))
    cv=lambda a:abs(a[:,1]/a[:,0]-1).max()*100
    print('   clipping: largest variance change of the three up to k0 %.4f %%, to .1 Hz %.4f %%; largest entry change %.7f at bin %d'%(cv(lowb),cv(tot),max(ch),np.argmax(ch)+1))
    for nm,a in zip(('mean','tilt','yaw'),range(3)):print('  ',nm,'low std',np.round(np.sqrt(lowb[a]),3),'var% ',np.round(100*(lowb[a]/lowb[a,0]-1),2),'| to .1Hz std',np.round(np.sqrt(tot[a]),3),'var%',np.round(100*(tot[a]/tot[a,0]-1),2),flush=True)
