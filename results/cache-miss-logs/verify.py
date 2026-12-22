"""Exit code 0 only if every check passes. Runs two independent halves at once (two threads). Needs data/, ho_*.json, rz_*.json."""
import random,itertools,glob,json,statistics as st,sys,os,subprocess
os.chdir(os.path.dirname(os.path.abspath(__file__)));sys.path.insert(0,'.')
from core import *
def rlog(rng,u,n):
    m=[rng.randrange(u)]
    while len(m)<n:
        y=rng.randrange(u)
        if y!=m[-1]: m.append(y)
    return m
def plain(req,K):
    q=[];miss=[]
    for x in req:
        h=x in q
        if h: q.remove(x)
        q.append(x);miss.append(not h)
        if len(q)>K: q.pop(0)
    return miss,q
def by_streams(m,C,D):
    """enumerate request streams and replay each in two plain LRU lists (does not use the victim-sequence model)"""
    pre=[-i for i in range(1,C+D+1)];lo=10**9;hi=-1
    def rec(req,i):
        nonlocal lo,hi
        if i==len(m):
            big=plain(req,C+D)[0];small=plain(req,C)[0];seen=set();c=0
            for x,a,b in zip(req,small,big):
                if a: c+= b and x in seen; seen.add(x)
            lo=min(lo,c);hi=max(hi,c);return
        res=plain(req,C)[1]
        for r in range(C):
            for h in itertools.permutations(res,r):
                if m[i] not in plain(req+list(h),C)[1]: rec(req+list(h)+[m[i]],i+1)
    rec(pre,0);return lo,hi
def small():
    from explore1 import exact;from second_route import interval,lp
    rng=random.Random(11);k=nt=0
    for C,D,n,reps in ((2,1,6,25),(2,2,7,12),(3,1,5,6)):
        for _ in range(reps):
            m=rlog(rng,D+3,n);a=by_streams(m,C,D);b=bounds(m,C,D)[:2];assert a==b,(m,C,D,a,b);k+=1;nt+=a[0]<a[1]
    print('stream enumeration equals formula:',k,'logs, nondegenerate',nt)
    for _ in range(2500):
        C,D=rng.randint(1,5),rng.randint(1,4);m=rlog(rng,rng.randint(3,9),rng.randint(5,13));assert exact(m,C,D)==bounds(m,C,D)[:2]
    print('exhaustive victim search equals formula: 2500 logs')
    for _ in range(300):
        C,D=rng.randint(1,12),rng.randint(1,12);m=rlog(rng,rng.randint(3,40),300);lo,hi,re,J=bounds(m,C,D);a,b,re2,g=interval(m,C,D)
        assert (a,b,re2)==(re-hi,re-lo,re) and (not g or C==1 or round(lp(g,C-1))==len(J))
    print('second route (stack distances + colouring) and linear program agree: 300 logs')
def large():
    from heldout_real import load;from second_route import interval;from budget import verified
    for name,N in (('web12',95607),('gradle',60000)):
        r=load(name,N);C=D=int(0.02*len(set(r)));pos,ev=lru_misses(r,C);m=[r[p] for p in pos]
        lo,hi,re,J=bounds(m,C,D);t=remisses(r,pos,C+D);assert lo<=t<=hi and t==curve_from_evictions(m,ev,D)
        for low,g in ((True,lo),(False,hi)):
            w,p=witness(m,C,D,low);q,_=lru_misses(w,C);j=sum(1 for z in q if z<p)
            assert [w[z] for z in q[j:]]==m and remisses(w,q[j:],C+D)==g
        print(name,'C=D=',C,'saved % min/true/max',[round(100*(re-z)/re,1) for z in (hi,t,lo)],'- both ends realised by explicit streams')
    x=json.load(open('ho_gradle_10.json'));r=load('gradle');pos,_=lru_misses(r,x['C']);m=[r[p] for p in pos]
    assert interval(m,x['C'],x['D'])[:3]==(x['smin'],x['smax'],x['remiss'])
    b,_=verified(m,x['C'],x['D'],x['hits'],False);assert x['remiss']-b==x['sameH_low'];print('held-out row recomputed by the second route')
    x=json.load(open('rz_web07_5.json'));from realism import config
    d=config(load('web07'),x['C'],x['D'],(16,64));assert all(d[k]==x[k] for k in ('real_low','real_high','strue','smin','smax','real_ceiling'))
    print('realistic row web07 recomputed: log reproduced, depth budget respected')
def table():
    d=[json.load(open(f)) for f in sorted(glob.glob('ho_*.json'))];assert len(d)==24
    assert all(x['smin']<=x['strue']<=x['smax'] and x['strue']==x['sevict'] for x in d)
    v=[x for x in d if x['remiss']];pc=lambda x,a:100*a/x['remiss'];ideal=st.median(pc(x,x['smax']-x['smin']) for x in v);assert len(v)==21 and ideal>=30
    s=[]
    for x in v:
        a=[z for z in (x['strue'],x['sameH_low'],x['sameH_high']) if z is not None];s.append((x['hits']>=4*x['misses'],pc(x,max(a)-min(a))))
    e=[w for f,w in s if f];assert len(e)==8 and st.median(e)>=15
    z=[json.load(open(f)) for f in sorted(glob.glob('rz_*.json'))];assert len(z)==21
    H={(x['trace'],x['C']):x for x in v}
    for x in z:
        h=H[x['trace'],x['C']];assert all(x[k]==h[k] for k in ('smin','smax','strue','remiss')) and x['smin']<=x['real_low']<=x['strue']<=x['real_high']<=x['real_ceiling']<=x['smax']
    w=[pc(x,x['real_high']-x['real_low']) for x in z];n=[abs(pc(x,x['snaive']-x['strue'])) for x in v]
    out=dict(ideal_median=round(ideal,1),realistic_median=round(st.median(w),1),realistic_range=[round(min(w),1),round(max(w),1)],
      same_hits_8_rows=round(st.median(e),1),same_hits_all_21=round(st.median(q for _,q in s),1),shortcut_error_median=round(st.median(n),1),shortcut_error_max=round(max(n),1),
      realistic_ceiling_minus_true_median=round(st.median(pc(x,x['real_ceiling']-x['strue']) for x in z),1),
      deep_hits_per_miss_median=round(st.median(x['deep_hits']/x['misses'] for x in z),2))
    r=json.load(open('result.json')).get('numbers')
    print(json.dumps(out));assert '--show' in sys.argv or r==out,'result.json differs from the saved tables';print('saved tables consistent' if '--show' in sys.argv else 'saved tables consistent with result.json')
if __name__=="__main__":
    part=[a for a in sys.argv[1:] if a in('small','large','table')]
    if part: globals()[part[0]]();sys.exit()
    p=[subprocess.Popen([sys.executable,'-B','verify.py',a]) for a in ('small','large')]
    bad=[q.wait() for q in p]+[subprocess.call([sys.executable,'-B','verify.py','table'])]
    if any(bad): sys.exit(1)
    print('ALL CHECKS PASS')
