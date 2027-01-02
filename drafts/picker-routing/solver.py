"""Exact DP for minimum tour subgraphs in rectangular warehouses, vectorised over a batch of instances.
Cost = length*BIG + (number of fully doubled subaisles).  All lengths are integers.
Instance: picks[i][r] = sorted offsets (0<x<L[r]) measured from cross-aisle r, aisle i; depot=None or (i,row)."""
import numpy as np
BIG=10**4; INF=10**13
def canon(par,lab):
    m={};out=[]
    for l in lab:
        if l==0: out.append(0)
        else: out.append(m.setdefault(l,len(m)+1))
    return tuple(par),tuple(out)
OPTS=['single','double','top','bot','gap','none']
def vstep(s,r,o):
    par,lab=list(s[0]),list(s[1])
    def vis(k):
        if lab[k]==0: lab[k]=max(lab)+1
    if o in('single','double'):
        vis(r);vis(r+1);a,b=lab[r],lab[r+1];lab=[a if x==b else x for x in lab]
        if o=='single': par[r]^=1;par[r+1]^=1
    elif o=='top': vis(r)
    elif o=='bot': vis(r+1)
    elif o=='gap': vis(r);vis(r+1)
    return canon(par,lab)
def hstep(s):
    par,lab=s;R=len(par);res=[]
    free=[k for k in range(R) if par[k]==0 and lab[k]]
    for mask in range(1<<len(free)):
        h=list(par)
        for q,k in enumerate(free):
            if mask>>q&1:h[k]=2
        if set(lab)-{0}<= {lab[k] for k in range(R) if h[k]} and any(h):
            res.append((canon(par,[lab[k] if h[k] else 0 for k in range(R)]),sum(h)))
    return res
class DP:
    def __init__(s,R):
        s.R=R;s.idx={};s.states=[]
        def add(x):
            if x not in s.idx: s.idx[x]=len(s.states);s.states.append(x);return True
            return False
        add(((0,)*R,(0,)*R));i=0;V=[[] for _ in range(R-1)];H=[]
        while i<len(s.states):
            x=s.states[i]
            for r in range(R-1):
                for o in range(6):
                    y=vstep(x,r,OPTS[o]);add(y);V[r].append((s.idx[y],i,o))
            for r in range(R): add(s.vis(x,r))
            for y,c in hstep(x): add(y);H.append((s.idx[y],i,c))
            i+=1
        s.n=len(s.states);s.dv=np.array([[s.idx[s.vis(x,r)] for x in s.states] for r in range(R)])
        def comp(T):
            T=np.array(sorted(T));d,st=np.unique(T[:,0],return_index=True);return d,st,T[:,1],T[:,2]
        s.V=[comp(t) for t in V];s.H=comp(H)
        s.lab=np.array([x[1] for x in s.states])
        s.fin=np.array([j for j,x in enumerate(s.states) if not any(x[0]) and max(x[1])==1])
    @staticmethod
    def vis(x,r):
        # depot vertex in row r must be visited, possibly only through a cross-aisle
        if x[1][r]: return x
        lab=list(x[1]);lab[r]=max(lab)+1;return canon(x[0],lab)
    def solve(s,VC,W,dep,back=False):
        """VC: (N,m,R-1,6) option costs; W: (m-1,) or (N,m-1) spacings (already *BIG); dep: (N,2) ints, -1 none"""
        N,m=VC.shape[:2];C=np.full((N,s.n),INF);C[:,0]=0
        W=np.broadcast_to(W,(N,m-1)) if m>1 else None;tr=[]
        def red(C,T,add):
            d,st,src,_=T;c=C[:,src]+add;out=np.full((N,s.n),INF);out[:,d]=np.minimum(np.minimum.reduceat(c,st,axis=1),INF)
            if back: tr.append((C,T,add,out))
            return out
        for i in range(m):
            for r in range(s.R-1): C=red(C,s.V[r],VC[:,i,r][:,s.V[r][3]])
            k=np.nonzero(dep[:,0]==i)[0]
            for q in k:
                n=np.full(s.n,INF);np.minimum.at(n,s.dv[dep[q,1]],C[q]);old=C[q].copy();C[q]=n
                if back: tr.append(('dep',s.dv[dep[q,1]],old,None))
            if i<m-1: C=red(C,s.H,W[:,i:i+1]*s.H[3][None,:])
        best=C[:,s.fin].min(1)
        if not back: return best
        j=s.fin[C[0,s.fin].argmin()];path=[]
        for (A,T,add,out) in reversed(tr):
            if isinstance(A,str):
                c=np.where(T==j,add,INF+1);j=int(c.argmin());continue
            d,st,src,o=T;k=np.searchsorted(d,j);e=st[k+1] if k+1<len(st) else len(src)
            c=A[0,src[st[k]:e]]+add[0,st[k]:e];q=st[k]+c.argmin();path.append((s.states[j],o[q]));j=src[q]
        return best,path[::-1]
def vcost(L,p):
    """option costs for one subaisle with sorted interior picks p"""
    if not p: return [L*BIG,2*L*BIG+1,INF,INF,INF,0]
    g=max([b-a for a,b in zip(p,p[1:])],default=None)
    return [L*BIG,2*L*BIG+1,2*p[-1]*BIG,2*(L-p[0])*BIG,INF if g is None else 2*(L-g)*BIG,INF]
def maxgap(L,p):
    q=[0]+list(p)+[L];return max(b-a for a,b in zip(q,q[1:]))
def build(insts):
    """insts: list of (L list, w scalar or list, picks, depot)"""
    m=len(insts[0][2])
    VC=np.array([[[vcost(L[r],P[i][r]) for r in range(len(L))] for i in range(m)] for L,w,P,d in insts],dtype=np.int64)
    W=np.array([[BIG*x for x in (w if hasattr(w,'__len__') else [w]*(m-1))] for L,w,P,d in insts],dtype=np.int64).reshape(len(insts),m-1)
    dep=np.array([d if d else (-1,-1) for *_,d in insts]);return VC,W,dep
def nodouble(VC,cells=None):
    V=VC.copy()
    if cells is None: V[...,1]=INF
    else: V[...,1]=np.where(cells,V[...,1],INF)
    return V
def show(dp,inst):
    VC,W,dep=build([inst]);b,path=dp.solve(VC,W,dep,True);m=len(inst[2]);R=dp.R;k=0;out=[]
    for i in range(m):
        out.append('aisle %d: '%i+' | '.join(OPTS[path[k+r][1]] for r in range(R-1)));k+=R-1
        if i<m-1:
            s=path[k][0];out.append('   cross: '+' '.join(str(0 if l==0 else 2-p) for p,l in zip(*s)));k+=1
    return int(b[0]//BIG),int(b[0]%BIG),'\n'.join(out)
