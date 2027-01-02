"""Piecewise quadratic dynamic programme (floating point, with tolerances) for
   max sum_{t=1..T} c_t s_t^2 + d_t s_t ,  lo_t<=s_t<=hi_t , s_{t-1}-s_t in [Lw_t,Uw_t], s_0 given.
Value functions are kept as lists of quadratic pieces [x0,x1,A,B,C,label] (A x^2+B x+C)."""
import math, random
EPS=1e-9
def ev(p,x): return (p[2]*x+p[3])*x+p[4]
def same(p,q): 
    return p[5]==q[5] and all(abs(p[i]-q[i])<=1e-7*(1+abs(p[i])) for i in (2,3,4))
def merge(P):
    R=[]
    for p in P:
        if p[1]-p[0]<=EPS and len(P)>1: continue
        if R and same(R[-1],p): R[-1][1]=p[1]
        else: R.append(list(p))
    return R or [list(P[0])]
def split(f):
    """cut pieces at stationary points"""
    out=[]
    for p in f:
        if abs(p[2])>1e-13:
            z=-p[3]/(2*p[2])
            if p[0]+EPS<z<p[1]-EPS:
                out.append([p[0],z]+list(p[2:])); out.append([z,p[1]]+list(p[2:])); continue
        out.append(list(p))
    return out
def hills(f):
    """local maxima (position,value) of the continuous piecewise quadratic f"""
    g=split(f); H=[]; n=len(g)
    vals=[ev(g[0],g[0][0])]+[ev(p,p[1]) for p in g]; xs=[g[0][0]]+[p[1] for p in g]
    tol=lambda v:1e-9*(1+abs(v))
    i=0
    while i<=n:
        j=i
        while j<n and abs(vals[j+1]-vals[i])<=tol(vals[i]) and (abs(g[j][2])<1e-13 or g[j][1]-g[j][0]<1e-6): j+=1
        if (i==0 or vals[i-1]<vals[i]) and (j==n or vals[j+1]<vals[i]): H.append((xs[i],xs[j],vals[i]))
        i=j+1
    return H
def smooth_up(f):
    """labels of pieces with an interior valley (stationary point of a strictly convex piece)"""
    return [p[5] for p in f if p[2]>1e-12 and p[0]+1e-7<-p[3]/(2*p[2])<p[1]-1e-7]
def window(f,L,U,lab):
    """W(s)=max_{x in [s-U,s-L]} f(x)"""
    if U-L<EPS: return [[p[0]+U,p[1]+U,p[2],p[3]-2*p[2]*U,p[4]-p[3]*U+p[2]*U*U,p[5]] for p in f]
    def sh(w): return [[p[0]+w,p[1]+w,p[2],p[3]-2*p[2]*w,p[4]-p[3]*w+p[2]*w*w,p[5]] for p in f]
    fL,fU=sh(L),sh(U); H=hills(f)
    a,b=f[0][0]+L,f[-1][1]+U
    X={a,b}
    for q in (fL,fU):
        for p in q: X.add(p[0]);X.add(p[1])
    for h in H: X.add(h[0]+L);X.add(h[1]+U)
    X=sorted(X); out=[]; iL=iU=0
    for x0,x1 in zip(X,X[1:]):
        if x1-x0<=EPS: continue
        m=(x0+x1)/2; cand=[]
        while iL<len(fL) and fL[iL][1]<m: iL+=1
        while iU<len(fU) and fU[iU][1]<m: iU+=1
        if iL<len(fL) and fL[iL][0]<=m: cand.append(fL[iL][2:])
        if iU<len(fU) and fU[iU][0]<=m: cand.append(fU[iU][2:])
        hv=[h[2] for h in H if h[0]+L<=m<=h[1]+U]
        if hv: cand.append([0.,0.,max(hv),lab])
        cuts={x0,x1}
        for i in range(len(cand)):
            for j in range(i):
                A,B,C=[cand[i][k]-cand[j][k] for k in range(3)]
                if abs(A)<1e-13:
                    r=[-C/B] if abs(B)>1e-13 else []
                else:
                    q=B*B-4*A*C
                    r=[] if q<0 else [(-B-math.sqrt(q))/(2*A),(-B+math.sqrt(q))/(2*A)]
                cuts.update(z for z in r if x0+EPS<z<x1-EPS)
        cuts=sorted(cuts)
        for y0,y1 in zip(cuts,cuts[1:]):
            y=(y0+y1)/2
            k=max(range(len(cand)),key=lambda k:((cand[k][0]*y+cand[k][1])*y+cand[k][2]))
            out.append([y0,y1]+list(cand[k]))
    return merge(out)
def clip(f,lo,hi):
    g=[[max(p[0],lo),min(p[1],hi)]+list(p[2:]) for p in f if min(p[1],hi)-max(p[0],lo)>EPS]
    if not g:
        for p in f:
            x=min(max(lo,p[0]),p[1])
            if lo-1e-7<=x<=hi+1e-7: return [[x,x]+list(p[2:])]
        return None
    return g
def solve(c,d,lo,hi,Lw,Uw,s0,stats=None):
    """index 0..T-1 stands for t=1..T. Returns optimum value (or None)."""
    T=len(c); f=[[lo[-1],hi[-1],c[-1],d[-1],0.,T]]
    for t in range(T-1,-1,-1):
        if stats is not None: stats.append((t+1,len(f),len(hills(f)),smooth_up(f)))
        W=window(f,Lw[t],Uw[t],t)
        if t==0: 
            W=clip(W,s0,s0); return None if W is None else ev(W[0],W[0][0])
        W=clip(W,lo[t-1],hi[t-1])
        if W is None: return None
        f=merge([[p[0],p[1],p[2]+c[t-1],p[3]+d[t-1],p[4],p[5]] for p in W])
