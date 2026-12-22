"""Re-checks every number in claim.md from saved inputs, two single-threaded workers, under a minute. Exits nonzero on any failure."""
import os
for v in("OMP","OPENBLAS","MKL","NUMEXPR"): os.environ[v+"_NUM_THREADS"]="1"
from exact import *
from fractions import Fraction as Fr
from multirun import floor
from scipy.stats import norm
import itertools,random,sys,time
def theorem():
    o=[];random.seed(1);good=pos=0
    while good<2000:                                    # exact rational arithmetic; a=x^2, d=y^2 so the root is rational
        x,y=Fr(random.randint(1,40),60),Fr(random.randint(1,40),60);rest=1-x*x-y*y
        if rest<=0: continue
        b=rest*Fr(random.randint(0,50),100);c=rest-b;g=x*y;S=(x+y)**2;s=x/(x+y)
        P=[(1,0,c-g),(0,1,b-g),(s,s,S)] if b>=g else [(s,s,b*S/g),(1,1,x*x-b*x*x/g),(0,0,y*y-b*y*y/g),(1,0,c-b)]
        P=[(Fr(u),Fr(v),w) for u,v,w in P]
        T=[sum(w*f(u,v) for u,v,w in P) for f in(lambda u,v:u*v,lambda u,v:u*(1-v),lambda u,v:(1-u)*v,lambda u,v:(1-u)*(1-v))]
        H=sum(w*max(u,v) for u,v,w in P)-max(sum(w*u for u,v,w in P),sum(w*v for u,v,w in P))
        if T!=[x*x,c,b,y*y] or H!=max(0,b-g) or min(w for *_,w in P)<0: break
        good+=1;pos+=b>g
    o.append(("lower end attained exactly",good==2000,f"{good} tables, {pos} with positive bound"))
    rng=np.random.default_rng(5);bad=idt=0
    for _ in range(10000):
        k=rng.integers(1,6);p=rng.beta(*rng.choice([.1,.5,1,4],2),size=(2,k));w=rng.dirichlet(np.ones(k));t=table_of(p[0],p[1],w);D=p[1]-p[0]
        bad+=not(lower(t)-1e-12<=gain(p[0],p[1],w)<=upper(t)+1e-12)
        g1=w@((1-p[0])*p[1]*D);g2=-(w@((1-p[1])*p[0]*D));idt=max(idt,abs(g1+g2-w@D**2));bad+=min(g1,g2)>gain(p[0],p[1],w)+1e-12
    o.append(("one-run interval and rerun certificate valid on 10000 populations",bad==0 and idt<1e-12,f"net wins of both sides sum to E(p-q)^2, error {idt:.0e}"))
    from scipy.optimize import linprog
    gr=np.linspace(0,1,61);X,Y=[z.ravel() for z in np.meshgrid(gr,gr)];A=np.array([X*Y,X*(1-Y),(1-X)*Y,(1-X)*(1-Y)]);d=[]
    for _ in range(25):
        t=rng.dirichlet([1,2,2,1]);r=linprog(np.maximum(X,Y),A_eq=A,b_eq=t,method="highs");d.append(r.fun-max(t[0]+t[1],t[0]+t[2])-lower(t))
    o.append(("linear program agrees with formula",min(d)>-1e-7 and max(d)<1e-3,f"{min(d):.0e}..{max(d):.0e}"))
    f=[r*floor(r) for r in(8,16)];o.append(("r-run ambiguity near 0.14/r (rate credited to Vinayak et al.)",all(.137<v<.1402 for v in f),str(np.round(f,4))))
    return o
def statistics():
    o=[];n=500;z=norm.isf(.05/9045);k0=next(k for k in range(1,250) if k/n>z*np.sqrt(k/n*(1-k/n)/n));p=.05;q=p/(1+p);k=np.arange(k0,n-k0+1)
    rej=(1-p*p)**n*(binom.pmf(k,n,q)*binom.sf(k0-1,n-k,q/(1-q))).sum()
    o.append(("old delta test is invalid",abs(rej-.215823)<1e-5,f"true zero gain, Bonferroni level 5.5e-6, rejects at least {100*rej:.2f}%"))
    m=40;tb=[(a,b,m-a-b) for a in range(m+1) for b in range(m+1-a)];R=np.array([p_zero(*t)<=.05 for t in tb]);T=np.array(tb);sz=[]
    for s in(.02,.05,.1,.2,.35,.5,.7,.9):                # boundary b^2=ad: a:b:d = s^2 : s(1-s) : (1-s)^2
        pr=np.array([s*s,s*(1-s),(1-s)**2]);pr/=pr.sum();sz.append(np.exp(gammaln(m+1)-gammaln(T+1).sum(1)+T@np.log(pr))[R].sum())
    o.append(("exact test keeps its level (full enumeration, 40 items)",.02<max(sz)<=.05,f"largest size {max(sz):.4f}"))
    rng=np.random.default_rng(3);r=[]
    for pr in([.0025,.0475,.0475,.9025],[.1,.2,.3,.4]): r.append(np.mean([p_gain(*x)<=.05 for x in rng.multinomial(500,pr,3000)]))
    o.append(("exact test at 500 items: size, then power",r[0]<=.06 and r[1]<=.06,f"red-team null {r[0]:.3f}, boundary null {r[1]:.3f}, power at (.05,.2,.55,.2) {np.mean([p_gain(*x)<=.05 for x in rng.multinomial(500,[.05,.2,.55,.2],2000)]):.2f}"))
    # shared randomness: scores (Z,1-Z), Z a fair coin per run, true gain 0
    fa=0
    for _ in range(4000):
        Z=rng.integers(0,2,500);S=Z==0;W=rng.integers(0,2,500);up=(W[S]==0).sum();dn=S.sum()-up;up2=(W[~S]==1).sum();dn2=(~S).sum()-up2;fa+=max(p_rerun(up,dn),p_rerun(up2,dn2))<=.05
    o.append(("shared-randomness example",fa/4000<=.05,f"one-run formula says 50 points, truth 0; fresh reruns falsely certify {fa/4000:.4f}"))
    s,dl=25,.5;m=int(np.ceil(reruns_needed(s,dl)));N=s*m;th=np.sqrt(2*np.log(20)/N);pw=[(2*rng.binomial(N,(1+e)/2,20000)/N-1>=th).mean() for e in(dl,0)]
    o.append(("planning rule 18/(s*delta^2)",abs(reruns_needed(1,1)-18)<.1 and pw[0]>=.8 and pw[1]<=.05,f"s=25, delta=0.5: {m} reruns, power {pw[0]:.2f}, false positives {pw[1]:.4f}"))
    return o
def swe():
    n,Y=load_swe("verified",500);X=Y.astype(int);A=X@X.T;s=X.sum(1);pr=np.array(list(itertools.combinations(range(len(n)),2)))
    a=A[pr[:,0],pr[:,1]];c=s[pr[:,0]]-a;b=s[pr[:,1]]-a;d=500-a-b-c;w=np.minimum(b,c);T=list(zip(a,b,c,d))
    pos=(w*w>a*d);p=np.array([p_gain(*x) for x in T]);cp=sum(cp_lower(*x,.05)>0 for x,k in zip(T,pos) if k)
    top=set(np.argsort(-s,kind="stable")[:20].tolist());k=np.array([u in top and v in top for u,v in pr])
    return [("SWE-bench Verified",len(T)==9045 and pos.sum()==6 and (p<.05).sum()==0 and cp==0,f"pairs {len(T)}, both unique solves {(w>0).mean():.3f}, plug-in positive {pos.sum()}, exact p<0.05 {(p<.05).sum()}, smallest p {p.min():.3f}, Clopper-Pearson positive {cp}"),
            ("SWE-bench top 20",pos[k].sum()==0 and k.sum()==190 and np.median(w[k])==25,f"plug-in positive 0/190, median apparent gain {np.median(w[k])/5:.1f} pt, median disagreement {100*np.median((b+c)[k])/500:.1f}% of items")]
def archive(nm,ch,e2,share):
    P=load_routing(nm)[ch].mean(2);N=P.shape[1];pr=list(itertools.combinations(range(11),2));H=np.array([gain(P[i],P[j]) for i,j in pr])
    one=sum(lower(table_of(P[i],P[j],np.full(N,1/N)))>0 for i,j in pr);L=np.array([two_run_certificate(P[i],P[j]) for i,j in pr]);q=np.maximum(L,0).sum()/H.sum()
    return [("two-run continuous certificates "+nm,one==0 and (L>1e-4).sum()==e2 and (L<=H+1e-9).all() and abs(q-share)<.002,f"one-run positive {one}/55, two-run positive {(L>1e-4).sum()}/55, share of 30-run gain {q:.4f}")]
def targeted(nm,ch,e1,e5):
    from rerun import run
    r=run(nm,ch);return [("targeted rerun "+nm,abs(r["certified"][0]-e1)<5e-3 and abs(r["certified"][3]-e5)<5e-3 and r["control"].max()<=.065,
        f"items rerun {100*r['cost']:.0f}%, gain certified at 5% after 1,2,3,5 reruns {np.round(r['certified'],2)}, share {r['share'][0]:.2f}, same-model false positives {np.round(r['control'],3)}")]
JOBS=[(swe,()),(theorem,()),(targeted,("math500","b_mathverify",.215,.447)),(targeted,("gsm8k","b_v2",.599,.835)),(targeted,("gpqa_diamond","b_v2",.810,.962)),(statistics,()),
      (archive,("math500","b_mathverify",40,.3935)),(archive,("gpqa_diamond","b_v2",55,.7775))]
def go(j): return j[0](*j[1])
if __name__=="__main__":
    from multiprocessing import Pool
    t=time.time();ok=True
    with Pool(2) as pool:
        for res in pool.imap(go,JOBS):
            for n,c,i in res: ok&=bool(c);print("PASS" if c else "FAIL",n,"|",i,flush=True)
    print("all passed" if ok else "FAILED",f"{time.time()-t:.0f}s");sys.exit(0 if ok else 1)
