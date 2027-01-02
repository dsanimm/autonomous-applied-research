from db import con
import time,sys,os
c=con(); c.execute("LOAD httpfs; SET http_timeout=120; SET http_retries=8")
U="https://huggingface.co/datasets/piebro/deutsche-bahn-data/resolve/f0155301c835a800034d42d1c61c655f61ef059d/monthly_processed_data/data-%s.parquet"
COL="eva,station_name,train_type,train_number,train_line_ride_id ride,train_line_station_num num,arrival_planned_time ap,arrival_change_time ac,departure_planned_time dp,departure_change_time dc,arrival_is_canceled ax,departure_is_canceled dx,is_additional_stop addl,is_replacement_train repl,replaced_train_number rnum,has_plan_record plan"
os.makedirs('ld',exist_ok=True)
for m in sys.argv[1:]:
    o=f'ld/{m}.parquet'
    if os.path.exists(o): continue
    for k in range(4):
        try:
            t=time.time()
            c.execute(f"COPY (select {COL} from read_parquet('{U%m}') where train_type in ('ICE','IC','EC','ECE','RJ','RJX','TGV','NJ','EN','FLX','WB','ES','EST','THA','D','ICD','ECB')) TO '{o}.part' (FORMAT parquet, COMPRESSION zstd)")
            os.replace(o+'.part',o); print(m,round(time.time()-t),os.path.getsize(o),flush=True); break
        except Exception as e: print(m,'ERR',str(e)[:200],flush=True); time.sleep(10)
