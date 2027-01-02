import random,itertools,time
from fractions import Fraction as Fr
from dp import *
def gpta(q,order,end=False,memo=None):
    memo={} if memo is None else memo
    def t(L):
        if not L: return 0
        if len(L)==1: return 1
        if L in memo: return memo[L]
        a,b=L[:2]
        if q[a]<q[b]: a,b=b,a
        R=L[2:]
        memo[L]=2-q[a]*q[b]+q[a]*t(R)+(1-q[a])*t(R+(b,) if end else (b,)+R)
        return memo[L]
    return t(tuple(order))
def best(q,end=False):
    memo={}
    return min((gpta(q,o,end,memo),o) for o in itertools.permutations(range(len(q))))
if __name__=='__main__':
    random.seed(2); t0=time.time()
    for n,r in ((3,50),(4,60),(5,60),(6,20),(7,3)):
        d=[0,0];worst=[(0,None)]*2
        for _ in range(r):
            m=random.random()
            q=[Fr(random.choice((6181,7071)) if m<.3 else random.randint(6181,7071),10000) for _ in range(n)]
            E,_=pairs(q)
            for k,end in enumerate((False,True)):
                g=best(q,end)[0]-E[-1]; d[k]+=g>0; worst[k]=max(worst[k],(g,q),key=lambda z:z[0])
        print(n,r,'strict gaps front/end',d,[(float(w[0]),sorted(map(float,w[1])) if w[1] else None) for w in worst],round(time.time()-t0,1),flush=True)
