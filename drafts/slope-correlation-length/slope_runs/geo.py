import os
for k in('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from scipy.optimize import minimize
# slope height 1, toe (0,0), crest (f,1), f=cot(beta); firm layer at y=-(D-1). circle through exit E and entry B=(xb,1), sagitta ratio k
def circ(ex,ey,xb,k):
    dx=xb-ex;dy=1-ey;c=np.hypot(dx,dy);r=c*(1+4*k*k)/(8*k);hw=2*np.arctan(2*k)
    nx,ny=-dy/c,dx/c;a=(ex+xb)/2+nx*(r-k*c);b=(ey+1)/2+ny*(r-k*c)
    return a,b,r,hw
def drive(ex,ey,xb,a,b,r,f):
    # moment about centre of unit-weight soil between surface and lower arc
    def surf(x0,x1,c0,c1):  # int (c0+c1 x)(x-a)dx
        g=lambda x:c1*x**3/3+(c0-c1*a)*x*x/2-c0*a*x
        return g(x1)-g(x0)
    top=surf(np.where(ex>0,ex,0.),f,0.,1/f) if f>0 else 0.
    top=top+surf(f,xb,1.,0.)
    A=lambda x:b*(x-a)**2/2+np.maximum(r*r-(x-a)**2,0)**1.5/3
    return top-(A(xb)-A(ex))
def NF(ex,ey,xb,k,f):
    a,b,r,hw=circ(ex,ey,xb,k);M=drive(ex,ey,xb,a,b,r,f)
    return np.where((M>0),2*hw*r*r/np.where(M>0,M,1),np.nan)   # F for cu/(gamma H)=1
def depth(ex,ey,xb,k):
    a,b,r,hw=circ(ex,ey,xb,k)
    low=np.where(ex<a,b-r,ey);return low,b
GX,GW=np.polynomial.legendre.leggauss(40);GX=(GX+1)/2;GW=GW/2
def pts(ex,ey,xb,k,q=GX):
    a,b,r,hw=circ(ex,ey,xb,k);t0=np.arctan2(ey-b,ex-a);t=t0[...,None]+2*hw[...,None]*q if np.ndim(t0) else t0+2*hw*q
    if np.ndim(t0):return a[:,None]+r[:,None]*np.cos(t),b[:,None]+r[:,None]*np.sin(t)
    return a+r*np.cos(t),b+r*np.sin(t)
def Rgeo(fun,cen,p,asp=(1,),h=1e-3):
    """fun=lnF(p); cen(p)->points(2,n); equal weights along arc"""
    n=len(p);E=np.eye(n)*h
    H=np.array([[(fun(p+E[i]+E[j])-fun(p+E[i]-E[j])-fun(p-E[i]+E[j])+fun(p-E[i]-E[j]))/4/h/h for j in range(n)]for i in range(n)])
    out=[]
    for a in asp:
        S=np.array([1/a,1.]);m=lambda q:(np.array(cen(q))@GW)*S
        J=np.array([(m(p+E[i])-m(p-E[i]))/2/h for i in range(n)]).T
        P=np.array(cen(p))*S[:,None];g2=((P-m(p)[:,None])**2).sum(0)@GW
        B=J@np.linalg.solve(H,J.T);out.append((np.trace(B)/g2,g2,np.trace(B)))
    return H,out
if __name__=='__main__':
    for deg in(90,75,60,53,50,45,40,30,26.565,18.435):
        f=1/np.tan(np.radians(deg));f=max(f,1e-12)
        fun=lambda p:float(np.log(NF(0.,0.,p[0],p[1],f)))
        best=min((minimize(lambda p:np.nan_to_num(fun(p),nan=9.) if p[1]>.01 and p[0]>f else 9.,(f+d,k),method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-13,maxiter=4000))for d in(.3,.8)for k in(.1,.2)),key=lambda r:r.fun)
        H,o=Rgeo(fun,lambda p:pts(0.,0.,p[0],p[1]),best.x,(1,5,10,20,50));lo,b=depth(0.,0.,*best.x)
        print(deg,'toe 1/N=%.4f'%np.exp(-best.fun),'p',best.x.round(3),'low %.3f cy %.2f'%(lo,b),'R',[round(x[0],3) for x in o],'g2 %.3f'%o[0][1],end=' ')
        for D in(1.5,2,3):
            # base circles tangent to y=-(D-1): parameters centre a, height b
            d=D-1.
            def bp(p):
                a,b=p;r=b+d;ex=a-np.sqrt(r*r-b*b);xb=a+np.sqrt(r*r-(1-b)**2);c=np.hypot(xb-ex,1);hw=np.arcsin(np.clip(c/2/r,0,1));
                return ex,xb,np.tan(hw/2)/2,b
            def fb(p):
                if p[1]<1:return 9.
                ex,xb,k,b=bp(p)
                if ex>0 or xb<f:return 9.
                return float(np.nan_to_num(np.log(NF(ex,0.,xb,k,f)),nan=9.))
            r=min((minimize(fb,(f/2,b0),method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-13,maxiter=4000)) for b0 in(1.2,2,3)),key=lambda r:r.fun)
            if r.fun<8:
                try:
                    H,o=Rgeo(fb,lambda p:pts(bp(p)[0],0.,bp(p)[1],bp(p)[2]),r.x);print('| D',D,'1/N=%.4f R=%.2f g2=%.2f ex %.2f'%(np.exp(-r.fun),o[0][0],o[0][1],bp(r.x)[0]),end=' ')
                except Exception as e:print('| D',D,e,end=' ')
        print()
