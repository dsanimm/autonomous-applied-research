import sys,json;from core import *;from budget import *;from readers import *
P=dict(w106=('w106.trace.xz','>I'),scarab=('scarab-recs.trace.xz','>q'),orm_busy=('orm-busy.trace.xz','>i'),orm_night=('orm-night.trace.xz','>i'),web07=('web07.trace.xz','>i'),web12=('web12.trace.xz','>i'),corda=('trace_vaultservice.gz','>q'),gradle=('build-cache.xz',None))
def load(k,N=300000):
    p,c=P[k];r=text('data/'+p) if c is None else binary('data/'+p,c);return dense(r[:N]),len(r)
if __name__=="__main__":
    for f in sys.argv[1:]:
        r,full=load(f);U=len(set(r));top=max(__import__('collections').Counter(r).values());print(f,'requests in file',full,'used',len(r),'distinct',U,'max freq',top,flush=True)
        for fr in (0.05,0.1,0.2):
            C=max(2,int(fr*U));D=C;pos,ev=lru_misses(r,C);m=[r[p] for p in pos];H=len(r)-len(m)
            lo,hi,re,J=bounds(m,C,D);tr=remisses(r,pos,C+D);nv=len(lru_misses(m,C+D)[0])-len(set(m));ex=curve_from_evictions(m,ev,D)
            a=b=(None,None)
            if H>=len(m): a=verified(m,C,D,H,True);b=verified(m,C,D,H,False)
            d=dict(trace=f,C=C,D=D,n=len(r),distinct=U,misses=len(m),hits=H,remiss=re,smin=re-hi,smax=re-lo,strue=re-tr,sevict=re-ex,snaive=re-nv,sameH_low=None if b[0] is None else re-b[0],sameH_high=None if a[0] is None else re-a[0])
            json.dump(d,open(f'ho_{f}_{int(100*fr)}.json','w'));q=lambda k:None if d[k] is None else round(100*d[k]/max(re,1),1)
            print(f,C,'H/M',round(H/len(m),2),'re',re,'min',q('smin'),'max',q('smax'),'true',q('strue'),'naive',q('snaive'),'sameH',q('sameH_low'),q('sameH_high'),flush=True)
