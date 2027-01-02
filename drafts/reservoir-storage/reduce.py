"""Partition-type reduction, start-of-period head: brute-force check on small integer items."""
import itertools,random
def best(U,B):
    n=len(U);h0=1;s0=B;a=[(U[i]-U[i+1])/2 for i in range(n-1)]+[0.]
    b=-1e9
    for u in itertools.product(*[range(x+1) for x in U]):
        if sum(u)!=B: continue
        s=s0;J=0
        for t in range(n): J+=u[t]*(h0+s); s+=a[t]-u[t]
        b=max(b,J)
    return b, B*(h0+s0+U[0]/2)-B*B/2
def check(N=60,seed=5):
    random.seed(seed);y=0
    for _ in range(N):
        U=sorted([random.randint(2,7) for _ in range(4)],reverse=True);B=random.randint(1,sum(U))
        v,K=best(U,B);ss=any(sum(c)==B for r in range(5) for c in itertools.combinations(U,r))
        assert v<=K+1e-9 and (abs(v-K)<1e-9)==ss,(U,B,v,K); y+=ss
    return y
if __name__=='__main__': print('agree; yes-instances',check())
