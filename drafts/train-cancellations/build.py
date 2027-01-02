"""Rebuild runs from ld/*.parquet into tables. build(c, months) -> tables st (planned stops) and run."""
FV="('ICE','IC','EC','ECE')"
def build(c,months):
    files="["+",".join(f"'ld/{m}.parquet'" for m in months)+"]"
    c.execute(f"""create or replace table raw as select hash(ride) h, num, train_type tt, try_cast(train_number as int) tn, eva, ap, dp,
      date_diff('minute',ap,ac)::int ad, date_diff('minute',dp,dc)::int dd, ax,dx,addl,plan, repl,
      coalesce(ap,dp) t, coalesce(ac,dc) ta from read_parquet({files}) where train_type in {FV}""")
    # a new run starts when the stop number does not increase or planned time jumps by more than 10 h
    c.execute("""create or replace table a as
      with x as (select *, lag(num) over w pn, lag(t) over w pt from raw window w as (partition by h order by t,num))
      select * exclude(pn,pt), sum(case when pn is null or num<=pn or date_diff('minute',pt,t)>600 then 1 else 0 end) over (partition by h order by t,num) r from x""")
    c.execute("drop table raw")
    # planned stops only; served flags
    c.execute("""create or replace table st as select h,r,tt,tn,eva,t,ap,dp,ad,dd,ax,dx,
       (ap is not null and not ax) sa, (dp is not null and not dx) sd,
       row_number() over (partition by h,r order by t,num) i, count(*) over (partition by h,r) n
       from a where plan and not addl and not repl""")
    c.execute("""create or replace table run as select h,r,any_value(tt) tt,any_value(tn) tn,min(t) t0,max(n) n,
       min(case when sa or sd then i end) f, max(case when sa or sd then i end) l,
       max(case when sa or sd then t end) tl from st group by h,r""")
    # served additional stops planned after the last served planned stop -> diverted tail
    c.execute("""create or replace table run as select run.*, coalesce(x.k,0) xtra from run left join
       (select a.h,a.r,count(*) k from a join run using(h,r) where (a.addl or not a.plan) and ((a.ap is not null and not a.ax) or (a.dp is not null and not a.dx)) and a.t>run.tl group by 1,2) x using(h,r)""")
    c.execute("""create or replace table st as select st.*, run.f,run.l,run.xtra, strftime(run.t0,'%Y-%m') m,
       case when sa then 'served' when run.l is null then 'full' when i<run.f then 'front' when i>run.l and run.xtra>0 then 'divert' when i>run.l then 'tail' else 'middle' end cls
       from st join run using(h,r)""")
    c.execute("drop table a")
