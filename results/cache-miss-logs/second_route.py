"""Headline interval by a route that shares no code with core.py: Olken-style stack distances for the low end, and for the high end
Carlisle-Lloyd k-colouring of the gaps in order of right endpoint. Optional LP dual as an optimality certificate."""
import bisect,json,sys
def gaps(log,D):
    """gap [a,t): a = first position at which D+1 distinct other items have been logged since the item's last log position"""
    n=len(log);last={};prev=[-1]*n
    for t,x in enumerate(log): prev[t]=last.get(x,-1);last[x]=t
    nx=[n]*n
    for t in range(n):
        if prev[t]>=0: nx[prev[t]]=t
    # first position a(s) with D+1 distinct items in log(s,a]: two pointers over s
    A=[n]*n;j=0;c=0
    for s in range(n):
        if s and s<=j and nx[s]>j: c-=1
        if j<s: j=s;c=0
        while c<D+1 and j+1<n:
            j+=1;c+=prev[j]<=s
        A[s]=j if c>=D+1 else n
    re=sum(p>=0 for p in prev)
    return [(A[p],t) for t,p in enumerate(prev) if p>=0 and A[p]<t],re
def colour(iv,k):
    """largest k-colourable subset: right-endpoint order, each gap goes to the colour freed latest but not after its start"""
    if k<=0: return 0
    free=[0]*min(k,len(iv)+1);m=0
    for a,t in sorted(iv,key=lambda z:(z[1],z[0])):
        i=bisect.bisect_right(free,a)-1
        if i>=0: del free[i];bisect.insort(free,t);m+=1
    return m
def interval(log,C,D):
    g,re=gaps(log,D);return re-len(g),re-len(g)+colour(g,C-1),re,g
def lp(iv,k):
    """LP optimum (integral: consecutive ones) from HiGHS; equals the largest subset with overlap <= k"""
    import numpy as np;from scipy.optimize import linprog;from scipy.sparse import csr_matrix
    st=sorted({a for a,_ in iv});R=[];J=[]
    for j,(a,t) in enumerate(iv):
        for i in range(bisect.bisect_left(st,a),bisect.bisect_left(st,t)): R.append(i);J.append(j)
    A=csr_matrix((np.ones(len(R)),(R,J)),shape=(len(st),len(iv)))
    s=linprog(-np.ones(len(iv)),A_ub=A,b_ub=np.full(len(st),k),bounds=(0,1),method='highs');assert s.status==0
    return -s.fun
if __name__=="__main__":
    from heldout_real import load;from core import lru_misses
    for f in sys.argv[1:]:
        r=load(f)
        for fr in (5,10,20):
            h=json.load(open(f'ho_{f}_{fr}.json'));C=h['C'];pos,_=lru_misses(r,C);a,b,re,g=interval([r[p] for p in pos],C,C)
            assert (a,b,re)==(h['smin'],h['smax'],h['remiss']),(f,fr,a,b,re,h);print(f,C,'matches',a,b,re,flush=True)
