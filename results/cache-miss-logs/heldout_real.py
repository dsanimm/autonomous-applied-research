import sys,json,gzip,lzma,time;from array import array;from realism import *;from heldout import P;from readers import dense
def load(k,N=300000):
    """same prefix as heldout.load, without decoding the whole file"""
    p,c=P[k];op=gzip.open if p.endswith('.gz') else lzma.open;out=[]
    if c is None:
        with op('data/'+p,'rt',errors='replace') as f:
            for s in f:
                w=s.split()
                if w and w[0]!='*': out.append(w[0])
                if len(out)==N: break
        return dense(out)
    a=array(c[1])
    with op('data/'+p,'rb') as f: b=f.read(N*a.itemsize)
    a.frombytes(b[:len(b)//a.itemsize*a.itemsize]);a.byteswap();return dense(a.tolist())
if __name__=="__main__":
    for a in sys.argv[1:]:
        f,fr=a.split(':');t=time.time();r=load(f);h=json.load(open(f'ho_{f}_{fr}.json'));C=h['C'];assert len(set(r))==h['distinct'] and len(r)==h['n']
        d=config(r,C,C,(16,64));assert (d['smin'],d['smax'],d['strue'],d['remiss'])==(h['smin'],h['smax'],h['strue'],h['remiss'])
        dep=depths(r,C);d.update(trace=f,misses=h['misses'],hits=h['hits'],deep_hits=sum(x>C//2 for x in dep),snaive=h['snaive']);json.dump(d,open(f'rz_{f}_{fr}.json','w'))
        p=lambda k:round(100*d[k]/d['remiss'],1)
        print(f,C,'ideal',p('smin'),p('smax'),'true',p('strue'),'real',p('real_low'),p('real_high'),'ceiling',p('real_ceiling'),d['grid'],'deep hits/miss',round(d['deep_hits']/d['misses'],3),round(time.time()-t),'s',flush=True)
