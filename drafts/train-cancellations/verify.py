"""Independent recount in NumPy from ld/*.parquet (DuckDB only reads the files). Exit 1 on failure.
Does not use build.py or analyse.py. Cut stops are all taken as late here, so gains are the upper versions.
Not repeated here: the gains that use trains which continued, the allowance for return runs, the intervals and the timing of the cuts."""
import json,sys,numpy as np
from db import con
PUB={'2025-12':61.7,'2026-01':52.1,'2026-02':59.4,'2026-03':62.1,'2026-04':64.4,'2026-05':61.1,'2026-06':52.6,'2026-07':52.6,'2026-08':54.2,'2026-09':52.4,'2026-10':56.2,'2026-11':55.0}
H=json.load(open('heldout.json')); c=con(); tot=np.zeros(9); A=B_=0.; P=[]; Mx=[]
e=lambda x:f"coalesce(epoch({x})/60,-1)::bigint"
for m in PUB:
    d=c.execute(f"""select hash(ride) h,num,hash(eva) s,{e('ap')} ap,{e('ac')} ac,{e('dp')} dp,{e('dc')} dc,ax::int ax,dx::int dx,(addl or not plan)::int x,repl::int repl
      from 'ld/{m}.parquet' where train_type in ('ICE','IC','EC','ECE')""").fetchnumpy()
    d={k:np.asarray(v) for k,v in d.items()}; t=np.where(d['ap']>=0,d['ap'],d['dp']); o=np.lexsort((d['num'],t,d['h'])); d={k:v[o] for k,v in d.items()}; t=t[o]
    new=np.r_[True,(d['h'][1:]!=d['h'][:-1])|(d['num'][1:]<=d['num'][:-1])|(t[1:]-t[:-1]>600)]; run=np.cumsum(new)-1
    sa=(d['ap']>=0)&(d['ax']==0); sd=(d['dp']>=0)&(d['dx']==0); sv=sa|sd; pl=(d['x']==0)&(d['repl']==0); R=run[-1]+1; ix=np.arange(len(t))
    last=np.full(R,-1); np.maximum.at(last,run[pl&sv],ix[pl&sv]); end=np.full(R,-1); np.maximum.at(end,run[pl],ix[pl])
    lt=np.where(last>=0,t[last],1<<60); extra=np.zeros(R,bool); extra[run[(d['x']==1)&sv&(t>lt[run])]]=True
    dl=np.where(sa,d['ac']-d['ap'],d['dc']-d['dp']); arr=pl&(d['ap']>=0); ok=arr&sa; pun=ok&(d['ac']-d['ap']<6)
    tail=arr&(ix>last[run])&(last[run]>=0)&~extra[run]; ld=dl[last[run]]
    v=np.array([ok.sum(),pun.sum(),arr.sum(),(tail&(ld>=60)).sum(),(tail&(ld>=6)).sum(),0,0,0,0]); 
    ex=pl&sv&(ix<end[run]); y=(ix==last[run])&~extra[run]; hi=dl>=60; lo=dl<6
    v[5:]=[(ex&hi).sum(),(ex&hi&y).sum(),(ex&lo).sum(),(ex&lo&y).sum()]; tot+=v; P.append(100*v[1]/v[0]); Mx.append(100*(v[1]/v[0]-v[1]/(v[0]+v[3])))
    k=np.unique(np.stack([d['s'].astype(np.int64)%(1<<40),t//60%24])[:,ex],axis=1,return_inverse=True)[1].ravel(); hh,ll,yy=hi[ex],lo[ex],y[ex]; n=k.max()+1
    n1,n0,a,b=[np.bincount(k[q],minlength=n).astype(float) for q in (hh,ll,hh&yy,ll&yy)]; N=np.maximum(n1+n0,1); A+=(a*n0/N).sum(); B_+=(b*n1/N).sum()
S,N,T,k60,k6,e1,y1,e0,y0=tot; p=N/S
r=dict(P0=100*p,gap=100*(p-N/T),share60=100*k60/(T-S),share6=100*k6/(T-S),gain60max=100*(p-N/(S+k60)),gain6max=100*(p-N/(S+k6)),rr=A/B_,haz60=100*y1/e1,haz_lt6=100*y0/e0,corr=np.corrcoef(P,list(PUB.values()))[0,1],worst_month60=max(Mx),max_abs_diff_pub=max(abs(a-b) for a,b in zip(P,PUB.values())))
q=H['pooled']; ref=dict(P0=q['P0'],gap=q['gap'],share60=q['ge60']['share_cancelled'],share6=q['ge6']['share_cancelled'],gain60max=q['ge60']['gain_max'],gain6max=q['ge6']['gain_max'],rr=H['mh_hour']['rr'])
bad=0
for z,v in r.items():
    f=''
    if z in ref: g=abs(v-ref[z])<=.02*abs(ref[z]); bad+=not g; f=f'main analysis {ref[z]:.3f} '+('ok' if g else 'MISMATCH')
    print(f'{z:18s}{v:9.3f}  {f}')
chk=[r['rr']>=5,1.5<r['gap']<4,r['share60']<15,r['share6']<35,.05<r['gain60max']<.4,r['worst_month60']<.6,r['corr']>.9,r['max_abs_diff_pub']<3.5]
print('claims',chk); sys.exit(bool(bad) or not all(chk))
