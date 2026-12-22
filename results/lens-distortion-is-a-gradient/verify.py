"""Re-checks claim.md. Usage: verify.py [theory|data]; no argument runs both. Needs numpy; uses the real cv2.undistortPoints if OpenCV is installed. ~1 min, 1 thread."""
import os
for v in ("OMP","OPENBLAS","MKL","NUMBA","NUMEXPR"): os.environ[v+"_NUM_THREADS"]="1"
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
SRC=Path(__file__).resolve().parent/"src"; T0=time.time(); fails=[]
def check(name,ok,info=""):
    print(("PASS " if ok else "FAIL ")+name,info,flush=True)
    if not ok: fails.append(name)

# ---- model: k=(k1,k2,k3), q=(p2,p1)
def rad(s,k): return 1+s*(k[0]+s*(k[1]+s*k[2]))                      # L
def dr(s,k):  return 1+s*(3*k[0]+s*(5*k[1]+s*7*k[2]))                # d(rL)/dr
def F(x,k,q):
    s=(x*x).sum(-1); return (rad(s,k)+2*(x@q))[...,None]*x+s[...,None]*q
def phi(x,k,q):
    s=(x*x).sum(-1); return s/2*(1+s*(k[0]/2+s*(k[1]/3+s*k[2]/4)))+(x@q)*s
def hess(x,k,q):
    s=(x*x).sum(-1); L=rad(s,k); Lp=k[0]+s*(2*k[1]+s*3*k[2]); d=x@q
    a=L+2*d+2*Lp*x[...,0]**2+4*x[...,0]*q[0]; c=L+2*d+2*Lp*x[...,1]**2+4*x[...,1]*q[1]
    b=2*Lp*x[...,0]*x[...,1]+2*(x[...,0]*q[1]+x[...,1]*q[0]); return a,b,c
def lam(x,k,q):
    a,b,c=hess(x,k,q); m=(a+c)/2; e=np.sqrt(((a-c)/2)**2+b*b); return m-e,m+e
def Rstar(k,Q):
    """first zero of min_{|x|=r} det DF, from polynomial roots in r (equals the proof's R* unless the minimum only touches 0)"""
    P=np.polynomial.Polynomial; r=P([0,1])
    L=P([1,0,k[0],0,k[1],0,k[2]]); R=P([1,0,3*k[0],0,5*k[1],0,7*k[2]])
    def roots(p):
        z=p.trim().roots() if p.trim().degree()>0 else np.array([]); z=z[(abs(z.imag)<1e-7*(1+abs(z)))].real; return z[z>1e-9]
    out=[]
    side=lambda t:R(t)+3*L(t)-16*Q*t
    out+=[t for t in roots(R-6*Q*r) if side(t)>=0]+[t for t in roots(L-2*Q*r) if side(t)>=0]
    out+=[t for t in roots((R-L)*(9*L-R)-64*Q*Q*r*r) if side(t)<0]
    return min(out) if out else np.inf
def solve(y,k,q,rho,itmax=300,tol=1e-13):
    """min phi(x)-y.x over |x|<=rho: better of projected-gradient and Newton step, so the PG rate always holds"""
    Q=np.hypot(*q); rr=np.linspace(0,rho,4001); s=rr*rr
    M=1.05*(np.maximum(abs(dr(s,k)),abs(rad(s,k)))+8*rr*Q).max()
    def proj(z): n=np.hypot(z[:,0],z[:,1]); return z*np.minimum(1,rho/np.maximum(n,1e-300))[:,None]
    f=lambda z,yy:phi(z,k,q)-(yy*z).sum(-1)
    x=proj(y.copy()); act=np.arange(len(y))
    for it in range(itmax):
        X=x[act]; Y=y[act]; g=F(X,k,q)-Y; pg=proj(X-g/M)
        a,b,c=hess(X,k,q); D=a*c-b*b
        nw=proj(X-np.stack([(c*g[:,0]-b*g[:,1])/D,(a*g[:,1]-b*g[:,0])/D],-1))
        rn=np.hypot(*(F(nw,k,q)-Y).T); z=np.where(((f(nw,Y)<=f(pg,Y))|(rn<1e-9))[:,None],nw,pg)
        step=np.hypot(*(z-X).T); x[act]=z; act=act[step>tol*(1+rho)]
        if not len(act): break
    return x,it+1
def fixed_point(y,k,q,n):
    x=y.copy()
    with np.errstate(all="ignore"):
        for _ in range(n):
            s=(x*x).sum(-1); L=rad(s,k); x=(y-2*(x@q)[:,None]*x-s[:,None]*q)/L[:,None]
    return x
def newton(y,k,q,n=50):
    x=y.copy()
    with np.errstate(all="ignore"):
        for _ in range(n):
            g=F(x,k,q)-y; a,b,c=hess(x,k,q); D=a*c-b*b; x=x-np.stack([(c*g[:,0]-b*g[:,1])/D,(a*g[:,1]-b*g[:,0])/D],-1)
    return x
res=lambda x,y,k,q:np.nan_to_num(np.hypot(*(F(x,k,q)-y).T),nan=np.inf)
rng=np.random.default_rng(20261222)

PART=sys.argv[1] if len(sys.argv)>1 else "all"
# ---- 1. gradient structure against the literal OpenCV formula, complex-step derivatives
if PART in ("all","theory"):
    def F_cv(x,y,k,q):
        r2=x*x+y*y; L=1+k[0]*r2+k[1]*r2**2+k[2]*r2**3; p1,p2=q[1],q[0]
        return x*L+2*p1*x*y+p2*(r2+2*x*x), y*L+p1*(r2+2*y*y)+2*p2*x*y
    w=0.
    for _ in range(10000):
        k=rng.normal(size=3)*[.5,.5,.5]; q=rng.normal(size=2)*.3; x,y=rng.uniform(-1.5,1.5,2); h=1e-30
        u=F_cv(x+1j*h,y,k,q); v=F_cv(x,y+1j*h,k,q); J=np.array([[u[0].imag,v[0].imag],[u[1].imag,v[1].imag]])/h
        a,b,c=hess(np.array([x,y]),k,q); w=max(w,abs(J-[[a,b],[b,c]]).max()/(1+abs(J).max()))
    check("Jacobian symmetric and equals Hessian (10k random)",w<1e-12,f"max rel violation {w:.1e}")

    # ---- 2. exact radius against brute force, random + adversarial (radial flat spots, large decentering)
    t=np.linspace(0,2*np.pi,361)[:-1]; U=np.stack([np.cos(t),np.sin(t)],-1); viol=0.; miss=0; nf=0; nint=0
    for i in range(3000):
        k=rng.normal(size=3)*[.6,.6,.4]; Q=10**rng.uniform(-4,0); al=rng.uniform(0,2*np.pi)
        if i%3==0: k=np.array([rng.uniform(0,6)*Q*Q,0,0])               # near the bijectivity threshold
        if i%3==1:                                                        # tuned so that the fold can leave the axis of q
            t0=rng.uniform(1.8,2.1); tau=rng.uniform(-.3,.5); L1=rng.uniform(1.2,6)
            k=np.linalg.solve([[1,1,1],[2,4,6],[4,16,36]],[L1-1,(t0-1)*L1,(tau+(t0-1)**2)*L1]); Q=np.sqrt((t0-1)*(9-t0))/8*L1
        q=Q*np.array([np.cos(al),np.sin(al)]); R=Rstar(k,Q); lim=min(R,20.)
        x=(np.linspace(1e-3,1-1e-6,40)*lim)[:,None,None]*U
        viol=max(viol,-(lam(x,k,q)[0]).min())
        if np.isfinite(R):
            nf+=1; s=R*R; L,Rp=rad(s,k),dr(s,k); a=np.clip(-(Rp+3*L)/(16*R),-Q,Q); nint+=a>-Q*(1-1e-9)
            th=al+np.arccos(a/Q); x=(R*(1+np.logspace(-9,-4,60)))[:,None]*np.array([np.cos(th),np.sin(th)])
            a_,b_,c_=hess(x,k,q); miss+=not((a_*c_-b_*b_)<0).any()   # negative window can be narrower than 1e-4
    check("Hessian positive definite inside R* (3k cases)",viol<=1e-9,f"max violation {max(viol,0):.1e}")
    check("det<0 just outside R* in the predicted direction",miss==0 and nint>0,f"{nf} finite radii, {nint} off-axis folds, {miss} misses")
    bad=0
    for _ in range(10000):
        Q=10**rng.uniform(-3,0); k1=Q*Q*rng.uniform(-5,8); R=Rstar((k1,0,0),Q); inv=k1>=3*Q*Q
        bad+= np.isfinite(R)==inv or (not inv and abs(R*(3*Q+np.sqrt(9*Q*Q-3*k1))-1)>1e-6)
    check("cubic model: bijective iff k1>=3(p1^2+p2^2), else R*=1/(3Q+sqrt(9Q^2-3k1))",bad==0,f"{bad}/10000 mismatches")


# ---- 3. published calibrations
if PART in ("all","data"):
    PIN={"dna_rendering.npz":"3a7cc86ca61283e3927198ce23a71fe4a00c595a32ec19e1b06c6989c9ad667d","jrdb.npz":"ef31f7e87856e4c518834fb5076a2e230e963d9f2c533c12dd5c0775353074e4"}
    for f,h in PIN.items(): check("sha256 "+f,hashlib.sha256((SRC/f).read_bytes()).hexdigest()==h)
    cams=[]
    z=np.load(SRC/"dna_rendering.npz",allow_pickle=False)
    for i,d,K,ct in zip(z["camera_indices"],z["distortion_coeffs"],z["intrinsic_matrices"],z["camera_types"]): cams.append((f"DNA-{i}",d,K,*((2048,2448) if ct=="5mp" else (3000,4096))))
    z=np.load(SRC/"jrdb.npz",allow_pickle=False)
    for n,d,K,wh in zip(z["camera_names"],z["distortion_coeffs"],z["intrinsic_matrices"],z["resolutions"]): cams.append((f"JRDB-{n}",d,K,*wh))
    cams.append(("kornia#3273",[-0.2535,0.0924,-0.0006,0.0007,-0.0191],np.array([[1917.36,0,1920],[0,1917.36,1080],[0,0,1.]]),3840,2160))
    NH=len(cams)                                                          # held out: never run through any solver before the method was fixed
    for n,d,f4,W,H in [("H36M-54138969",[-0.207098910824901,0.247775183068982,-0.00142447157470321,-0.000975698859470499,-0.00307515035078854],(1145.049,1143.781,512.542,515.451),1000,1002),
      ("H36M-55011271",[-0.194213629607385,0.240408539138292,-0.0027408943961907,-0.001619026613787,0.00681997559022603],(1149.676,1147.592,508.849,508.065),1000,1000),
      ("TUM-fr1",[0.262383,-0.953104,-0.005358,0.002628,1.163314],(517.306,516.469,318.643,255.314),640,480),
      ("TUM-fr2",[0.231222,-0.784899,-0.003257,-0.000105,0.917205],(520.909,521.007,325.141,249.702),640,480),
      ("USGS-c2",[-0.20742297,0.115792505,0.000107451,-0.000425105,0],(3577.255,3578.436,1031.716,806.785),2048,1536),
      ("CMU-c0",[-0.399431,0.188924,0.000153,0.000571,0],(868.993,866.063,525.942,420.043),1024,768),
      ("OpenCV-left",[-.26637260909660682,-.038588898922304653,.0017831947042852964,-.00028122100441115472,.23839153080878486],(535.916,535.916,342.283,235.571),640,480)]:
        cams.append((n,d,np.array([[f4[0],0,f4[2]],[0,f4[1],f4[3]],[0,0,1.]]),W,H))
    try:
        import cv2; cv2.setNumThreads(1)
        def cvfix(uv,K,d,n): return cv2.undistortPointsIter(uv.reshape(-1,1,2),K,d,None,None,(cv2.TERM_CRITERIA_COUNT,n,0)).reshape(-1,2)
    except ImportError: cv2=None; print("OpenCV absent: using re-implemented iteration")
    print("camera        R*     no-preimage%  cv5%  cv200%  rep%  newton%  convex-max-res(px)"); rows={}
    for n,d,K,W,H in cams:
        d=np.asarray(d,float); K=np.asarray(K,float); k=d[[0,1,4]]; q=d[[3,2]]; Q=np.hypot(*q); R=Rstar(k,Q)
        u,v=np.meshgrid(np.linspace(0,W-1,100),np.linspace(0,H-1,100)); uv=np.stack([u,v],-1).reshape(-1,2)
        y=(uv-K[[0,1],2])/K[[0,1],[0,1]]; fx=K[0,0]; ym=np.hypot(*y.T).max()
        if np.isfinite(R): rho=R*(1-1e-6)
        else:
            rho=1.
            while rho*(rad(rho**2,k)-3*Q*rho)<=ym: rho*=1.25
        x,it=solve(y,k,q,rho); e=res(x,y,k,q)*fx; on=np.hypot(*x.T)>=rho*(1-1e-9); inside=~on
        fix=lambda m:(cvfix(uv,K,d,m) if cv2 else fixed_point(y,k,q,m))
        e5,e200=[res(fix(m),y,k,q)*fx>.5 for m in (5,200)]
        rep=np.zeros(len(y),bool); s=(x*x).sum(-1); rep[inside]=(lam(x,k,q)[1]>2*rad(s,k))[inside]
        nw=res(newton(y,k,q),y,k,q)*fx>.5
        rows[n]=dict(R=R,no=on.mean(),e5=e5.mean(),e200=e200.mean(),rep=rep.mean(),worst=e[inside].max(),e200_in=(e200&inside).mean(),nw_in=(nw&inside).mean(),rep_not_fail=(rep&~e200).mean(),fail_not_rep=(e200&inside&~rep).mean(),it=it)
        r=rows[n]; print(f"{n:13s} {R:7.4f} {100*r['no']:8.2f} {100*r['e5']:9.2f} {100*r['e200']:7.2f} {100*r['rep']:6.2f} {100*r['nw_in']:6.2f}   {r['worst']:.1e}  it={it} | inside: fp200 fail {100*r['e200_in']:.2f}  repelling-but-ok {100*r['rep_not_fail']:.2f} fail-not-repelling {100*r['fail_not_rep']:.2f}",flush=True)
    d=np.array([-0.2535,0.0924,-0.0006,0.0007,-0.0191]); k=d[[0,1,4]]; q=d[[3,2]]; K=cams[NH-1][2]; R=Rstar(k,np.hypot(*q))
    corner=np.array([[0,0],[0,2159],[3840,0],[3839,2160.]]); y=(corner-K[[0,1],2])/1917.36
    tt=np.linspace(0,2*np.pi,3601); b=F(R*np.stack([np.cos(tt),np.sin(tt)],-1),k,q); bmax=np.hypot(*b.T).max()
    rc=res(cvfix(corner,K,d,5) if cv2 else fixed_point(y,k,q,5),y,k,q)*1917.36
    check("kornia #3273: all four corners lie outside F(disc R*)",np.hypot(*y.T).min()>bmax,f"corner radius {np.hypot(*y.T).min():.4f} > {bmax:.4f}; OpenCV 5-iteration answers miss by {np.round(rc,1)} px")
    allr=list(rows.values())
    check("OpenCV after 200 iterations fails on every repelling pixel",max(r["rep_not_fail"] for r in allr)==0)
    check("held-out calibrations: OpenCV failures inside F(disc) only where a repelling region exists",all(r["e200_in"]==0 for r in allr[NH:] if r["rep"]==0))
    check("DNA-45 and DNA-48: globally bijective, OpenCV still fails",all(np.isinf(rows[n]["R"]) and rows[n]["e200"]>.005 for n in("DNA-45","DNA-48")))
    check("convex solve exact on every pixel that has a fold-free preimage",max(r["worst"] for r in rows.values())<1e-6)

print("time %.0fs"%(time.time()-T0)); print("ALL PASS" if not fails else f"FAILED {fails}"); sys.exit(bool(fails))
