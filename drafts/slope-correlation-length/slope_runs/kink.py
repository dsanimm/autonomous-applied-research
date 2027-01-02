from geo import *
import numpy as np
f=1/np.tan(np.radians(60));fun=lambda p:float(np.log(NF(0.,0.,p[0],p[1],f)));o=minimize(fun,(f+.8,.16),method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-13))
for h in(1e-3,1e-4):print('exit in front / on face: slope of ln F',(np.log(NF(-h,0.,*o.x,f))-o.fun)/h,(np.log(NF(f*h,h,*o.x,f))-o.fun)/h)
def fb(a,b,d):
    r=b+d;ex=a-np.sqrt(r*r-b*b);xb=a+np.sqrt(r*r-(1-b)**2);hw=np.arcsin(min(np.hypot(xb-ex,1)/2/r,1));return float(np.log(NF(ex,0.,xb,np.tan(hw/2)/2,f)))
q=lambda d:minimize(lambda p:fb(p[0],p[1],d) if p[1]>1 else 9,(f/2,2.),method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-13)).fun
print('deep circle: slope of ln F for shallower tangent depth',(q(.99)-q(1.))/.01)
