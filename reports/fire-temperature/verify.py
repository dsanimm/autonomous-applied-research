"""Re-checks claim.md. Needs numpy, scipy only. Exit code 1 on any failure."""
import glob,sys,numpy as np
from scipy.optimize import brentq
c1=1.191042972e8;c2=14387.7688
bad=[]
def ck(name,ok,info=''):
    print('ok  ' if ok else 'FAIL',name,info)
    if not ok: bad.append(name)
def band(l,w=0.):
    g=np.array([l]) if w==0 else np.linspace(l-w/2,l+w/2,41)
    def P(T):
        T=np.asarray(T,float)[...,None];return (c1/g**5/np.expm1(c2/(g*T))).mean(-1)
    def dP(T):
        T=np.asarray(T,float)[...,None];x=c2/(g*T);return (c1/g**5/np.expm1(x)*x/T/(-np.expm1(-x))).mean(-1)
    return P,dP
SETS={'MODIS 3.96/11.03':(band(3.96),band(11.03)),'VIIRS I 3.74/11.45, finite width':(band(3.74,.38),band(11.45,1.9)),
      'VIIRS M 4.05/10.76':(band(4.05),band(10.76)),'ABI 3.9/11.2, finite width':(band(3.9,.2),band(11.2,.8))}
def tstar(b4,T11b,s):
    (P4,d4),(P11,d11)=s;x=float(P11(T11b))
    return brentq(lambda T:float(d4(T)/d11(T)*(P11(T)-x)-P4(T)+b4),T11b,4000,xtol=1e-11)
inv=lambda P,v:brentq(lambda t:float(P(t))-v,120,4000,xtol=1e-11)
rng=np.random.default_rng(5)
for nm,s in SETS.items():
    (P4,d4),(P11,d11)=s
    T=np.linspace(150,3000,20000);ck(nm+': P4\'/P11\' strictly increasing',np.all(np.diff(d4(T)/d11(T))>0))
    # count admissible roots by brute scan; compare with the geometric prediction
    mism=0;two=0;viol=0;hot=0;n=600
    for k in range(n):
        T11b=rng.uniform(250,335);gap=rng.choice([0,1e-2,.1,1,3,8,-1e-2,-1,-6]) # gap=T11b-T4b
        T4b=T11b-gap;x,y=float(P11(T11b)),float(P4(T4b));lo=max(T4b,T11b)
        Tf=lo+np.exp(rng.uniform(np.log(.05),np.log(1200)));p=1. if k%10==0 else np.exp(rng.uniform(np.log(1e-7),0))
        dx,dy=p*(float(P11(Tf))-x),p*(float(P4(Tf))-y)
        g=lo+np.concatenate([np.geomspace(1e-9,50,2500),np.linspace(50.05,2500,2500)])
        v=(P4(g)-y)*dx-(P11(g)-x)*dy;i=np.flatnonzero(np.sign(v[1:])*np.sign(v[:-1])<0)
        fr=lambda t:(float(P4(t))-y)*dx-(float(P11(t))-x)*dy
        tt=[brentq(fr,g[j],g[j+1],xtol=1e-12,rtol=1e-15) for j in i]
        roots=[(t,q) for t,q in((t,dx/(float(P11(t))-x)) for t in tt) if q<=1+1e-7]   # refined roots, area fraction <=1
        if gap<=0: pred=1
        else:
            Ts=tstar(y,T11b,s)
            if Tf<Ts: # Tf is the cool root; is the ratio below the hot limit (scan top)?
                pred=2 if fr(g[-1])>0 else 1
            else:     # Tf is the hot root; cool twin T1 admissible iff p1<=1
                r=dy/dx;f=lambda t:float(P4(t))-y-r*(float(P11(t))-x)
                T1=brentq(f,T11b,Ts) if f(Ts)<0 else Ts;pred=2 if dx<=(float(P11(T1))-x)*(1+1e-7) else 1
            if abs(Tf-Ts)<.02: continue
        if len(roots)!=pred: mism+=1;print('   mismatch',gap,T11b,Tf,p,pred,roots)
        if pred==2:
            two+=1;t4,t11=inv(P4,y+dy),inv(P11,x+dx)
            if t4>t11+1e-6: viol+=1
            if min(t for t,_ in roots)>tstar(0,T11b,s): hot+=1
    ck(nm+': brute root count = predicted count',mism==0,f'{n} cases, {two} with two admissible roots')
    ck(nm+': two-root pixels all have T4<=T11',viol==0 and two>30)
    ck(nm+': cooler root always below the zero-4um-background bound',hot==0)
# explicit counterexample, sand-like background, 300 K, emissivity 0.80/0.96, no sky term
s=SETS['MODIS 3.96/11.03'];(P4,_),(P11,_)=s
y,x=.8*float(P4(300)),.96*float(P11(300));T4b,T11b=inv(P4,y),inv(P11,x)
T2,p2=800.,2e-5;dy,dx=p2*(float(P4(T2))-y),p2*(float(P11(T2))-x)
T1=brentq(lambda t:(float(P4(t))-y)*dx-(float(P11(t))-x)*dy,T11b+1e-6,tstar(y,T11b,s),xtol=1e-12);p1=dx/(float(P11(T1))-x)
res=max(abs(p1*(float(P4(T1))-y)/dy-1),abs(p1*(float(P11(T1))-x)/dx-1))
print(f'   background T4b={T4b:.2f} T11b={T11b:.2f}; fire 800 K, p={p2:g}  <->  {T1:.3f} K, p={p1:.4f}; pixel T4={inv(P4,y+dy):.3f} T11={inv(P11,x+dx):.3f}')
ck('explicit counterexample: both temperature-area pairs reproduce both radiances',res<1e-7 and 0<p1<1 and T1>T11b)
for tb,b in((270,297.5),(300,334.5),(330,372.5)): ck(f'bound at T11b={tb}',abs(tstar(0,tb,s)-b)<.06,f'{tstar(0,tb,s):.1f} K')
for e11,e4 in((.98,.946),(.95,.868)): ck(f'emissivity threshold e11={e11}',abs(float(P4(inv(P11,e11*float(P11(300)))))/float(P4(300))-e4)<.001)
sys.exit(bool(bad))
