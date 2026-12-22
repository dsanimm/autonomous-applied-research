"""Targeted-rerun check on the repeated-run archives (exploratory: these files had already been opened).
Pick items only the challenger solved in run 1, rerun both systems m more times on just those items, count net wins."""
from exact import *
import itertools
SETS=(("gsm8k","b_v2"),("math500","b_mathverify"),("gpqa_diamond","b_v2"))
def one_way(ch,ba,r,ms,R,sh=0):
    """challenger, baseline: (items,R) arrays; run r picks the items; sh shifts the baseline's draws (same-model control). Returns s and (up,down) per m."""
    S=(ch[:,r]==1)&(ba[:,(r+sh)%R]==0); C=ch[S].astype(int);B=ba[S].astype(int);o=[]
    for m in ms:
        i=(r+(2 if sh else 1)+np.arange(m)*(2 if sh else 1))%R; D=C[:,i]-B[:,(i+sh)%R]; o.append(((D>0).sum(),(D<0).sum()))
    return S.sum(),o
def run(name,ch,ms=(1,2,3,5)):
    X=load_routing(name)[ch];M,N,R=X.shape;P=X.mean(2);pr=list(itertools.combinations(range(M),2))
    acc=np.zeros(len(ms));acb=np.zeros(len(ms));net=np.zeros((len(pr),len(ms)));cost=[];Hs=[]
    for k,(i,j) in enumerate(pr):
        Hs.append(gain(P[i],P[j]));g=np.zeros((2,len(ms)))
        for r in range(R):
            s1,a=one_way(X[i],X[j],r,ms,R);s2,b=one_way(X[j],X[i],r,ms,R);cost.append((s1+s2)/N)
            for t,m in enumerate(ms):
                p=max(p_rerun(*a[t]),p_rerun(*b[t]));acc[t]+=p<=.05;acb[t]+=p<=.05/len(pr)
                g[0,t]+=(a[t][0]-a[t][1])/(N*m*R);g[1,t]+=(b[t][0]-b[t][1])/(N*m*R)
        net[k]=g.min(0)
    n=len(pr)*R;fp=np.zeros(len(ms));c=0
    ms2=[m for m in ms if 2*m+2<=R]
    for i in range(M):
        for r in range(R):
            s1,a=one_way(X[i],X[i],r,ms2,R,1);c+=1
            for t in range(len(ms2)): fp[t]+=p_rerun(*a[t])<=.05
    return dict(name=name,ms=ms,cost=float(np.mean(cost)),certified=acc/n,certified_bonf=acb/n,share=np.maximum(net,0).sum(0)/sum(Hs),pos=(net[:,0]>0).sum(),control=fp/c)
if __name__=="__main__":
    import sys
    for n,c in SETS:
        if len(sys.argv)<2 or n in sys.argv[1:]: print(run(n,c),flush=True)
