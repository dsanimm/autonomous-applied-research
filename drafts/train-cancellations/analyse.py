"""python analyse.py OUT MONTH... : all registered quantities, by month and pooled."""
import sys,json,os
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
from db import con
from build import build
import numpy as np
def rows(c,s): return c.execute(s).fetchall()
def table(c,s): return np.array(c.execute(s).fetchall(),dtype=float)
def prep(c,cut6=6):
    # delay at last served stop d; expected punctuality of cut stops from comparable trains that continued
    c.execute("""create or replace table last as select st.h,st.r,st.eva leva,st.t lt,case when sa then ad else dd end d from st where i=l""")
    c.execute("""create or replace table sx as select st.*,last.d d,date_diff('minute',last.lt,st.t) ahead from st left join last using(h,r) where ap is not null""")
    bd="least(greatest({0},-1),60)"; bd2="case when {0}<=30 then greatest({0},-1) when {0}<=45 then 31 when {0}<60 then 46 when {0}<120 then 60 else 120 end"
    ba="least(floor({0}/30.0),12)"
    # donors: pairs (served stop a, later served arrival b) of the same run
    c.execute(f"""create or replace table don as select {bd2.format('x.d')} bd,{ba.format("date_diff('minute',x.t,y.t)")} ba,count(*) n,avg((y.ad<{cut6})::int) p
      from (select h,r,i,t,case when sa then ad else dd end d from st where (sa or sd) and hash(h,r)%2=0) x join st y on x.h=y.h and x.r=y.r and y.i>x.i and y.sa group by 1,2""")
    c.execute(f"""create or replace table cut as select sx.*, coalesce(p, case when d<{cut6} then 1 else 0 end) ep from sx left join don on don.bd={bd2.format('sx.d')} and don.ba={ba.format('sx.ahead')} where cls in ('tail','divert')""")
    # front-cut runs started at a station where a >=60 min late run had just been cut
    c.execute("""create or replace table link as select distinct b.h,b.r from
      (select st.h,st.r,eva,coalesce(dp,t) td,tn from st where i=f and f>1) b join
      (select st.h,st.r,st.eva,st.t+to_minutes(d) te,tn from st join last using(h,r) where i=l and l<n and xtra=0 and d>=60) q
      on b.eva=q.eva and not (b.h=q.h and b.r=q.r) and date_diff('minute',q.te,b.td) between -30 and 180""")
def measures(c,where="true",cut6=6):
    S,N=rows(c,f"select count(*),sum((ad<{cut6})::int) from sx where cls='served' and {where}")[0]
    T=rows(c,f"select count(*) from sx where {where}")[0][0]
    cl=dict(rows(c,f"select cls,count(*) from sx where {where} group by 1"))
    P0=N/S; o=dict(S=S,T=T,P0=100*P0,P1=100*N/T,gap=100*(P0-N/T),cls=cl)
    nc=T-S
    def g(k,e): return 100*(P0-(N+e)/(S+k))
    for nm,w in (('ge60',"cls='tail' and d>=60"),('ge6',f"cls='tail' and d>={cut6}"),('alltail',"cls='tail'")):
        k,e=rows(c,f"select count(*),coalesce(sum(ep),0) from cut where {w} and {where}")[0]
        o[nm]=dict(stops=k,share_cancelled=100*k/nc,gain=g(k,e),gain_max=g(k,0),exp_punct=100*e/max(k,1))
    # generous ceiling for knock-on: cut stops of >=60 tails late, linked front-cut stops late, and every punctual stop of the linked runs late
    kt=o['ge60']['stops']
    kf=rows(c,f"select count(*) from sx join link using(h,r) where cls='front' and {where}")[0][0]
    fl=rows(c,f"select coalesce(sum((ad<{cut6})::int),0) from sx join link using(h,r) where cls='served' and {where}")[0][0]
    o['ceiling_turn']=dict(linked_front_stops=kf,flipped=fl,gain=100*(P0-(N-fl)/(S+kt+kf)))
    return o
def hazard(c,strata,where="true",B=200,seed=1,lo="d<6",hi="d>=60"):
    """Mantel-Haenszel risk ratio for 'this is the last served stop' and day-cluster bootstrap"""
    X=table(c,f"""with e as (select h,r,eva,t,case when sa then ad else dd end d,(i=l and xtra=0)::int y from st where (sa or sd) and i<n and {where}),
      k as (select *,dense_rank() over (order by {strata}) s,date_diff('day',date '2025-01-01',t::date) dy from e where ({lo}) or ({hi})),
      g as (select s from k group by s having sum(y)>0 and count(distinct ({hi}))=2)
      select s,dy,({hi})::int,count(*),sum(y) from k where s in (select s from g) group by 1,2,3""")
    s=np.unique(X[:,0],return_inverse=True)[1]; days,di=np.unique(X[:,1],return_inverse=True)
    hi_=X[:,2]; n=X[:,3]; y=X[:,4]; K=s.max()+1
    def mh(w):
        n1=np.bincount(s,w*n*hi_,K);n0=np.bincount(s,w*n*(1-hi_),K);a=np.bincount(s,w*y*hi_,K);b=np.bincount(s,w*y*(1-hi_),K);N=np.maximum(n1+n0,1e-9)
        return (a*n0/N).sum()/max((b*n1/N).sum(),1e-9), (a*n0/N-b*n1/N).sum()/max((n1*n0/N).sum(),1e-9)
    rr,rd=mh(np.ones(len(s))); rng=np.random.default_rng(seed); bs=[]
    for _ in range(B):
        w=np.bincount(rng.integers(0,len(days),len(days)),minlength=len(days)).astype(float)[di]; bs.append(mh(w)[0])
    return dict(rr=rr,lo=float(np.quantile(bs,.025)),hi=float(np.quantile(bs,.975)),riskdiff_pct=100*rd,strata=int(K),events_hi=int((y*hi_).sum()),events_lo=int((y*(1-hi_)).sum()))
def raw(c,where="true"):
    return [list(x) for x in rows(c,f"""select case when d<6 then 0 when d<15 then 6 when d<30 then 15 when d<60 then 30 when d<90 then 60 when d<120 then 90 else 120 end b,count(*),sum(y),100*avg(y) from
      (select case when sa then ad else dd end d,(i=l and xtra=0)::int y from st where (sa or sd) and i<n and {where}) group by 1 order by 1""")]
SH="eva,hour(t),date_trunc('month',t)"; SD="eva,t::date"
if __name__=='__main__':
    out=sys.argv[1]; months=sys.argv[2:]
    c=con(); build(c,months); prep(c)
    c.execute(f"delete from st where m not in ({','.join(repr(m) for m in months)})")
    R=dict(months=months,pooled=measures(c),by_month={m:measures(c,f"m='{m}'") for m in months},raw=raw(c),
      mh_hour=hazard(c,SH),mh_date=hazard(c,SD),mh_month={m:hazard(c,"eva,hour(t)",f"m='{m}'",B=0 or 1) for m in months},
      pooled_le6=None,runs=rows(c,"select count(*),sum((l is null)::int),sum((l<n and xtra=0)::int) from run")[0])
    # daily table for bootstrap of the pooled gains
    D=table(c,"""select strftime(t::date,'%Y%m%d')::int,sum((cls='served')::int),sum((cls='served' and ad<6)::int),count(*) from sx group by 1""")
    C=table(c,"""select strftime(t::date,'%Y%m%d')::int,sum((d>=60)::int),sum(case when d>=60 then ep else 0 end),sum((d>=6)::int),sum(case when d>=6 then ep else 0 end) from cut where cls='tail' group by 1""")
    ix={d:i for i,d in enumerate(D[:,0])}; E=np.zeros((len(D),4))
    for z in C: E[ix[z[0]]]=z[1:]
    rng=np.random.default_rng(2); bb=[]
    for _ in range(2000):
        k=rng.integers(0,len(D),len(D)); S,N,T=D[k,1:].sum(0); e=E[k].sum(0); P=N/S
        bb.append([P-N/T,P-(N+e[1])/(S+e[0]),P-(N+e[3])/(S+e[2])])
    R['ci_gap_ge60_ge6']=(100*np.quantile(bb,[.025,.975],axis=0)).T.tolist()
    prep(c,7); R['pooled_le6']=measures(c,cut6=7); R['P0_le6_month']={m:measures(c,f"m='{m}'",7)['P0'] for m in months}
    json.dump(R,open(out,'w'),indent=1,default=float); print(json.dumps({k:v for k,v in R.items() if k!='by_month'},indent=None,default=float))
