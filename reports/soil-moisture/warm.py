import numpy as np
from model import *
from roots import roots
def second(th,e,m,i,g,w,rat,s,Q):
    wp=1-(1-w)*rat;H,V=fresnel(e,th);rH,rV=rough(H,V,s,Q);tH,tV=tb(rH[i],g,wp),tb(rV[i],g,wp)
    return tH,tV,[(round(float(x),4),round(float(y),4)) for x,y in roots(tH,tV,m,H,V,s,Q,wp)]
