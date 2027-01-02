# smallest window constant c for which the inside rule works, given Tijdeman group seats; random search for bad trees
import sys,random,time; sys.path.insert(0,'explore'); from sim import tijdeman,cei
def ok(G,win,num,den):
    D=sum(map(sum,G)); a=[[0]*len(g) for g in G]
    for t,i in enumerate(win,1):
        g=G[i]; b=a[i]; j=None; best=None
        for l in range(len(g)):
            if den*(b[l]+1)*D<den*t*g[l]+num*D:
                dl=cei(den*b[l]*D+num*D,den*g[l])
                if best is None or dl<best: best=dl;j=l
        if j is None or best<t: return False
        b[j]+=1
    return True
rng=random.Random(9); t0=time.time(); worst=0; n=0
while time.time()-t0<200:
    k=rng.randint(3,9); m=rng.choice((1,1,2,3)); D=rng.randint(60,900); cut=sorted(rng.sample(range(1,D),k-1)); W=[b-a for a,b in zip([0]+cut,cut+[D])]; G=[]
    for w in W:
        g=[]; 
        for _ in range(m):
            e=rng.choice((1,1,2,3,rng.randint(1,20))); 
            if w>e+1: g.append(e); w-=e
        G.append((w,*g))
    D=sum(map(sum,G)); win=tijdeman([sum(g) for g in G],D,D); n+=1
    if ok(G,win,int(worst*1000)+1,1000): continue
    lo,hi=int(worst*1000)+1,1500
    while hi-lo>1:
        mid=(lo+hi)//2
        if ok(G,win,mid,1000): hi=mid
        else: lo=mid
    worst=hi/1000; print(worst,k,"groups D",D,G if len(str(G))<150 else "",flush=True)
print("trees",n,"worst",worst)
