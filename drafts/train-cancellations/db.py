import sys,os
H=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(H,'lib'))
import duckdb
os.makedirs(os.path.join(H,'dl','tmp'),exist_ok=True)  # spill folder
def con():
    c=duckdb.connect(); c.execute("SET threads=1; SET memory_limit='300MB'; SET preserve_insertion_order=false")
    c.execute(f"SET extension_directory='{H.replace(os.sep,'/')}/lib/ext'; SET temp_directory='{H.replace(os.sep,'/')}/dl/tmp'"); return c
