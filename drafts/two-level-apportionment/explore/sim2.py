# same trees as sim.py; inside rule with the smallest window constant that misses no deadline up to H
import sys,random,statistics as st; sys.path.insert(0,'explore')
from sim import rtree,tijdeman,cei,measure
def run(G,win,num,den=100):
    D=sum(map(sum,G)); a=[[0]*len(g) for g in G]; seq=[]
    for t,i in enumerate(win,1):
        g=G[i]; b=a[i]; rel=[(cei((den*b[l]+num)*D,den*g[l]),l) for l in range(len(g)) if den*(b[l]+1)*D<den*t*g[l]+num*D]
        if not rel or min(rel)[0]<t: return None
        l=min(rel)[1]; b[l]+=1; seq.append((i,l))
    return seq
rng=random.Random(2027)
for name,ng,nm,sp,H,N in (("4 groups of 2-5",4,(2,5),.8,300,60),("8 groups of 3-8",8,(3,8),.8,300,60),("16 groups of 5-20",16,(5,20),.8,600,25)):
    r=[]
    for _ in range(N):
        G=rtree(rng,ng,nm,sp); D=sum(map(sum,G)); win=tijdeman([sum(g) for g in G],D,H)
        for c in range(100,151):
            s=run(G,win,c)
            if s:
                m=measure(G,s)
                if m[1]<c/100+1e-9: break
        r.append((c/100,m))
    print(name,"c median",st.median(x[0] for x in r),"max",max(x[0] for x in r),"member dev median %.3f max %.3f"%(st.median(x[1][1] for x in r),max(x[1][1] for x in r)),"share of house sizes outside quota %.3f"%(sum(x[1][2] for x in r)/N/H),"trees with exact quota",sum(x[1][2]==0 for x in r),flush=True)
