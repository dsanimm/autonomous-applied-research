import time
from mc import *
def se(a):a=np.asarray(a,float).reshape(-1,2,125).mean(1).ravel();return a.std(ddof=1)/a.size**.5   # draws come as z,-z in blocks of 125: use pair means
t=time.time();Fs=(1.1,1.3,1.5,2.0)
print('worked example: P(theta)/Pinf; columns F=',Fs)
for D,kind,ths in((1,'sq',(.5,1,2,4)),(2,'sq',(.5,1,2,4)),(1,'exp',(1,4)),(2,'exp',(2,4))):
    for th in ths:
        o,*_=sim(60,D,th,kind,(.3,.5),40000,seed=77+int(10*th))
        print(D,kind,th,*['V%.1f '%V+' '.join('%.3f(%.3f)'%((x<1/F).mean()/pinf(F,V),se(x<1/F)/pinf(F,V)) for F in Fs) for x,V in zip(o,(.3,.5))],round(time.time()-t),flush=True)
print('Pinf',[[round(float(pinf(F,V)),3) for F in Fs] for V in(.3,.5)])
Vs=[.2,.3,.4,.5,.6]
for th in(1,2,4):
    o,*_=sim(26.565,2,th,'exp',Vs,8000,seed=int(th*10));F=1.25
    r=[float((x<1/F).mean()-pinf(F,V)) for x,V in zip(o,Vs)];c=[Vs[m]+.1*(-r[m])/(r[m+1]-r[m]) for m in range(4) if r[m]<0<=r[m+1]];print('26.565 F1.25 theta',th,np.round(c,3),round(time.time()-t),flush=True)
