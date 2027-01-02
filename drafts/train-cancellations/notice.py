"""When was the cut entered, and how late was the train then? python notice.py MONTH
Needs chg2/MONTH.parquet, the archive's change records with columns id and clt (time of the change). fetch.py does not download them.
t0 is the first planned time of the run in the archive: an arrival where the first stop has one, otherwise a departure.
Counting only cuts entered strictly after the first planned departure gives the same counts for November 2026 (second reader's recount)."""
import sys
from db import con
from build import build
m=sys.argv[1]; c=con(); build(c,[m])
c.execute(f"""create table cg as select hash(regexp_extract(id,'^(.*)-\\d{{10}}-\\d+$',1)) h, split_part(id,'-',-1)::int num, strptime(regexp_extract(id,'-(\\d{{10}})-\\d+$',1),'%y%m%d%H%M') s0, clt from 'chg2/{m}.parquet'""")
c.execute(f"create table nm as select hash(ride) h,train_line_station_num num,eva,t from (select ride,num train_line_station_num,eva,coalesce(ap,dp) t from 'ld/{m}.parquet')")
# first cancelled arrival after the last served stop
c.execute("""create table k as select st.h,st.r,st.t,st.eva,run.t0,x.d,x.lt from st join run using(h,r) join (select h,r,t lt,case when sa then ad else dd end d from st where i=l) x using(h,r) where st.i=run.l+1 and st.xtra=0 and st.ap is not null""")
c.execute("""create table j as select k.*,cg.clt from k left join nm on nm.h=k.h and nm.eva=k.eva and nm.t=k.t left join cg on cg.h=k.h and cg.num=nm.num and k.t>=cg.s0 and k.t<cg.s0+interval 24 hour""")
# delay at the last stop already reached when the cut was entered
c.execute("""create table z as select j.h,j.r,any_value(j.d) d,any_value(j.clt) clt,any_value(j.t0) t0,any_value(j.lt) lt,
  arg_max(case when s.sa then s.ad else s.dd end,s.i) filter(where s.t+to_minutes(case when s.sa then s.ad else s.dd end)<=j.clt) dk
  from j join st s on s.h=j.h and s.r=j.r and (s.sa or s.sd) group by 1,2""")
for x in c.execute("""select case when d<6 then '1 <6' when d<30 then '2 6-29' when d<60 then '3 30-59' else '4 60+' end b,count(*) cuts,avg((clt is not null)::int) known,
  avg((clt<t0)::int) before_start, avg((clt<t0-interval 12 hour)::int) before12h,
  avg((dk>=60)::int) filter(where clt>=t0) late60_at_entry, avg((dk>=30)::int) filter(where clt>=t0) late30_at_entry, median(dk), avg((clt>=t0 and dk>=30)::int) filter(where clt is not null) both30 from z group by 1 order by 1""").fetchall(): print(x)
print('>=60 cuts: n, entered after start, of those >=30 late at last stop reached (unknown counted as no), unknown', c.execute("select count(*),sum((clt>=t0)::int),sum((clt>=t0 and coalesce(dk,-99)>=30)::int),sum((clt>=t0 and dk is null)::int) from z where d>=60").fetchone())
