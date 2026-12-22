"""Re-checks every number of the claim from the files in data/ (NumPy + Shapely). Exit code 0 only if all checks pass.
Does not import the code that produced the data. Double precision; comparisons carry explicit slack."""
import sys,os,json,zipfile,struct,time,numpy as np,shapely
from collections import Counter
from shapely.geometry import Polygon
from shapely.ops import unary_union
os.chdir(os.path.dirname(os.path.abspath(__file__))); t0=time.time(); bad=[]
def check(name,ok,info=''): print(('ok   ' if ok else 'FAIL ')+name,info,flush=True); bad.extend([] if ok else [name])
KM=1/6371.; lo0,la0=np.radians(-96.),np.radians(38.5)
c0=np.array([np.cos(la0)*np.cos(lo0),np.cos(la0)*np.sin(lo0),np.sin(la0)]); e1=np.array([-np.sin(lo0),np.cos(lo0),0]); e2=np.cross(c0,e1)
def sph(lon,lat): a,b=np.radians(lon),np.radians(lat); return np.stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)],-1)
def gno(X): return np.stack([X@e1,X@e2],-1)/(X@c0)[...,None]          # great circles -> straight lines
def ign(q): X=c0+q[...,:1]*e1+q[...,1:]*e2; return X/np.linalg.norm(X,axis=-1,keepdims=True)
def dist(a,b): return 2*np.arcsin(np.minimum(np.linalg.norm(a-b,axis=-1)/2,1))
# ---------- Census outline, 48 states + DC
def census():
    z=zipfile.ZipFile('data/us_nation_5m.zip'); b=z.read([n for n in z.namelist() if n.endswith('.shp')][0]); o=100; out=[]
    while o<len(b):
        ln=struct.unpack('>i',b[o+4:o+8])[0]*2; r=b[o+8:o+8+ln]; o+=8+ln; k,m=struct.unpack('<2i',r[36:44]); st=list(struct.unpack('<%di'%k,r[44:44+4*k]))+[m]
        xy=np.frombuffer(r[44+4*k:44+4*k+16*m],'<f8').reshape(-1,2)
        for i in range(k):
            q=xy[st[i]:st[i+1]]
            if -126<q[:,0].min() and q[:,0].max()<-66 and 24<q[:,1].min() and q[:,1].max()<50: out.append(Polygon(gno(sph(q[:,0],q[:,1]))).buffer(0))
    return unary_union(out)
US=census(); main=max(US.geoms,key=lambda g:g.area); print('outline pieces',len(US.geoms))
# ---------- 1. piecewise map: certified ratio, coverage, no overlap
V=np.loadtxt('data/map_vertices.csv',delimiter=',',skiprows=1); T=np.loadtxt('data/map_triangles.csv',delimiter=',',skiprows=1,dtype=int)
X=sph(V[:,1],V[:,2]); G=gno(X); F=V[:,3:5]; nb=int(V[:,5].sum()); outer=Polygon(G[:nb])
check('outline polygon covers all 48-state land',outer.is_valid and outer.contains(US))
E=Counter(); D=Counter()
for t in T:
    for a,b in((t[0],t[1]),(t[1],t[2]),(t[2],t[0])): E[frozenset((a,b))]+=1; D[(a,b)]+=1
ring={frozenset((k,(k+1)%nb)) for k in range(nb)}; cr=lambda P:(lambda u,v:u[:,0]*v[:,1]-u[:,1]*v[:,0])(P[T[:,1]]-P[T[:,0]],P[T[:,2]]-P[T[:,0]])
check('triangles tile the polygon',max(D.values())==1 and {e for e,k in E.items() if k==1}==ring and max(E.values())==2 and cr(G).min()>0 and abs(cr(G).sum()/2-outer.area)<1e-12,len(T))
check('no overlap: all image triangles positive, image outline simple',cr(F).min()>0 and Polygon(F[:nb]).is_valid)
p=X[T]; u,v=p[:,1]-p[:,0],p[:,2]-p[:,0]; n=np.cross(u,v); n/=np.linalg.norm(n,axis=1)[:,None]; h=abs((n*p[:,0]).sum(1)); q1=u/np.linalg.norm(u,axis=1)[:,None]; q2=np.cross(n,q1)
A=np.stack([np.stack([(u*q1).sum(1),(v*q1).sum(1)],-1),np.stack([(u*q2).sum(1),(v*q2).sum(1)],-1)],1); B=np.stack([F[T[:,1]]-F[T[:,0]],F[T[:,2]]-F[T[:,0]]],-1)
s=np.linalg.svd(B@np.linalg.inv(A),compute_uv=False); up=(s[:,0]/h).max()/(s[:,1]*h).min(); check('piecewise map ratio < 1.00715',up<1.00715,'%.6f'%up)
# ---------- 2. polynomial map
J=json.load(open('data/polynomial_degree7.json')); terms=[(a,b,x+1j*y) for a,b,x,y in J['terms']]; S=.4
def aeqd(X): c=np.clip(X@c0,-1,1); t=np.arccos(c); k=np.where(t>1e-7,t/np.sin(np.maximum(t,1e-7)),1); return np.stack([X@e1*k,X@e2*k],-1)
def pw(x,k): return x**k if k>0 else np.ones_like(x)
def der(w,i,j):   # d^i_u d^j_v f
    x,y=w[:,0]/S,w[:,1]/S; r=np.zeros(len(w),complex)
    for a,b,c in terms:
        if a>=i and b>=j: r+=c*np.prod(np.arange(a-i+1,a+1))*np.prod(np.arange(b-j+1,b+1))*pw(x,a-i)*pw(y,b-j)/S**(i+j)
    return r
def scales(w):
    fu,fv=der(w,1,0),der(w,0,1); t=np.linalg.norm(w,axis=1); k=np.where(t>1e-7,t/np.sin(np.maximum(t,1e-7)),1); m=np.maximum(t,1e-12); c,d=w[:,0]/m,w[:,1]/m
    a11,a12,a22=c*c+k*d*d,(1-k)*c*d,d*d+k*c*c; gu,gv=fu*a11+fv*a12,fu*a12+fv*a22; z,zb=abs(gu-1j*gv)/2,abs(gu+1j*gv)/2
    return z+zb,z-zb,((fu-1j*fv)/2).real-abs(fu+1j*fv)/2
def cells(region,step):  # centres of square cells whose union covers region
    x0,y0,x1,y1=region.bounds; g=np.stack(np.meshgrid(np.arange(x0,x1+step,step),np.arange(y0,y1+step,step)),-1).reshape(-1,2); reg=region.buffer(step*.7072); shapely.prepare(reg); g=g[shapely.contains_xy(reg,g[:,0],g[:,1])]; assert abs(g).max()+step<=S; return g
M4=sum(abs(c)*max((a+b)*(a+b-1)*(a+b-2)*(a+b-3),0) for a,b,c in terms)/S**4
def second(g,eta):  # sup of |D^2 f| over the cells: centre values, then sup|D^3 f|*eta, with |D^3 f| from centres plus M4*eta
    d3=np.sqrt(abs(der(g,3,0))**2+3*abs(der(g,2,1))**2+3*abs(der(g,1,2))**2+abs(der(g,0,3))**2).max()+M4*eta
    return np.sqrt(abs(der(g,2,0))**2+2*abs(der(g,1,1))**2+abs(der(g,0,2))**2).max()+d3*eta
def certify(region,HI,LO,step=.002):
    """True if every cell is proved to have largest scale <= HI and smallest >= LO, splitting undecided cells in four"""
    g=cells(region,step); Lip=second(g,step*.7072)*1.06+1.1*.2; tot=0      # constants: proof.md, section 2
    while len(g):
        eta=step*.7072; hi,lw,_=scales(g); tot+=len(g); g=g[(hi+Lip*eta>HI)|(lw-Lip*eta<LO)]; step/=2
        if step<1e-6 or len(g)>3e6: return False,Lip,tot
        g=(g[:,None]+step/2*np.array([[1,1],[1,-1],[-1,1],[-1,-1]])).reshape(-1,2); reg=region.buffer(step*.7072); shapely.prepare(reg); g=g[shapely.contains_xy(reg,g[:,0],g[:,1])]   # drop cells that miss the region
    return True,Lip,tot
R=np.vstack([G[:nb]*(1-t)+np.roll(G[:nb],-1,0)*t for t in np.arange(0,1,.1)]); R=np.stack([R[k::nb] for k in range(nb)]).reshape(-1,2); Pw=Polygon(aeqd(ign(R))).buffer(1e-5)
LO=.9999; ok,Lip,ng=certify(Pw,1.00999*LO,LO)
check('degree-7 polynomial ratio < 1.010',ok,'(Lipschitz %.3f, %d cells)'%(Lip,ng))
hull=Pw.convex_hull; g=cells(hull,.001); inj=scales(g)[2].min()-second(g,.00071)*.00071; check('polynomial map one-to-one on the convex hull',inj>0,'%.4f'%inj)
# ---------- 3. lower bounds
def arcs(x,A,B):  # distance from point x to polygon edges (great arcs)
    N=np.cross(A,B); N/=np.linalg.norm(N,axis=1)[:,None]; ins=(np.cross(N,A)@x>0)&(np.cross(B,N)@x>0); return np.where(ins,np.arcsin(np.minimum(abs(N@x),1)),np.minimum(dist(x,A),dist(x,B))).min()
def lower(name,region):
    c=np.load('data/cert_%s.npz'%name); P=Polygon(c['poly']); L1=float(c['L1']); q=c['p']; Y=ign(c['nodes']); W=ign(c['poly']); shapely.prepare(P)
    check(name+': polygon inside region',P.is_valid and region.contains(P)); cache={}
    def inball(hub,ids):
        k=tuple(hub); x=ign(hub)
        if k not in cache: cache[k]=arcs(x,W[:-1],W[1:]) if P.contains(shapely.Point(hub)) else -1
        return L1*dist(x,Y[ids]).max()<cache[k]*(1-1e-8)
    st,cb=c['strut'],c['cable']; check(name+': struts and triangles lie in admissible balls',all(inball(a,b) for a,b in zip(c['strut_hub'],st)) and all(inball(a,b) for a,b in zip(c['tri_hub'],c['tri'])),(len(st),len(c['tri'])))
    check(name+': cables stay inside polygon',shapely.covers(P,shapely.linestrings(c['nodes'][cb])).all(),len(cb))
    # rotation intervals of chords
    rmax=max(cache.values()); TW=(rmax/np.sin(rmax))**2; rel=[]; key=lambda a,b:(min(a,b),max(a,b)); ang=lambda a,b,c:np.arccos((b*b+c*c-a*a)/(2*b*c))
    for t in c['tri']:
        i,j,k=t; z=[complex(*q[m]) for m in (i,j,k)]
        if ((z[1]-z[0]).conjugate()*(z[2]-z[0])).imag<0: j,k=k,j
        for i,j,k in((i,j,k),(j,k,i),(k,i,j)):
            a,b,d=dist(Y[j],Y[k]),dist(Y[i],Y[k]),dist(Y[i],Y[j]); assert max((L1*d*TW)**2-a*a-b*b,(L1*b*TW)**2-a*a-d*d,(L1*a*TW)**2-b*b-d*d)<0 and np.linalg.det([Y[i],Y[j],Y[k]])>0   # orientation (proof.md, Lemma 2)
            assert (L1*d)**2<a*a+b*b and (L1*b)**2<a*a+d*d and (L1*a)**2<b*b+d*d   # monotonicity
            z0=complex(*(q[j]-q[i])); z1=complex(*(q[k]-q[i])); a0=np.angle(z1/z0); assert 0<a0<np.pi
            rel.append((key(i,j),key(i,k),ang(a,L1*b,L1*d)-a0,ang(L1*a,b,d)-a0))
    I={key(*c['root']):(0.,0.)}; inf=float('inf')
    for _ in range(60):
        ch=False
        for x,y,m0,m1 in rel:
            for x,y,m0,m1 in((x,y,m0,m1),(y,x,-m1,-m0)):
                if x in I:
                    l,h_=I[x]; l2,h2=I.get(y,(-inf,inf)); assert max(abs(l+m0),abs(h_+m1))<3; nl,nh=max(l2,l+m0),min(h2,h_+m1)
                    if nl>l2 or nh<h2: I[y]=(nl,nh); ch=True
        if not ch: break
    rot=np.array([max(abs(I[key(*b)][0]+c['shift']),abs(I[key(*b)][1]+c['shift'])) for b in st])+1e-9
    e=lambda b:(lambda d:d/np.linalg.norm(d,axis=1)[:,None])(q[b[:,1]]-q[b[:,0]]); Fc,Fs=c['Fc'],c['Fs']; res=np.zeros_like(q)
    for b,F_ in((cb,Fc),(st,-Fs)): f=F_[:,None]*e(b); np.add.at(res,b[:,0],f); np.add.at(res,b[:,1],-f)
    dc,ds=dist(Y[cb[:,0]],Y[cb[:,1]]),dist(Y[st[:,0]],Y[st[:,1]]); slack=2*np.linalg.norm(res,axis=1).sum()
    check(name+': forces nonnegative, rotations < pi/2',Fc.min()>=0 and Fs.min()>=0 and rot.max()<1.5,'max rotation %.4f rad, imbalance %.1e'%(rot.max(),slack))
    b=((Fs*ds*np.cos(rot)).sum()-slack)/(Fc*dc).sum(); check(name+': assumed ceiling exceeds bound',b<L1,L1); return b
b1=lower('land',main); check('land-only lower bound > 1.0060',b1>1.0060,'%.6f'%b1)
cl=US.buffer(15*KM).buffer(-15*KM); cl=max(getattr(cl,'geoms',[cl]),key=lambda g:g.area); box=Polygon(gno(sph(np.array([-88.6,-84.8,-84.75,-88.6]),np.array([41.4,41.4,46.3,46.3]))))
lk=Polygon(cl.exterior).difference(US).intersection(box); lk=max(getattr(lk,'geoms',[lk]),key=lambda g:g.area); wl=max(unary_union([US,lk.buffer(.3*KM)]).geoms,key=lambda g:g.area)
b2=lower('lake',wl); check('lower bound with Lake Michigan > 1.0063',b2>1.0063,'%.6f'%b2)
# ---------- 4. standard maps on the same latitude range, largest inscribed disk
lat=np.radians([24.521152,49.384358]); ph=np.linspace(*lat,20001); a,b=np.radians([29.5,45.5]); n=(np.sin(a)+np.sin(b))/2; k=np.sqrt(np.cos(a)**2+2*n*(np.sin(a)-np.sin(ph)))/np.cos(ph); al=np.maximum(k,1/k).max()**2
a,b=np.radians([33,45]); tn=lambda p:np.tan(np.pi/4+p/2); n=np.log(np.cos(a)/np.cos(b))/np.log(tn(b)/tn(a)); k=np.cos(a)*tn(a)**n/(np.cos(ph)*tn(ph)**n); lc=k.max()/k.min()
check('Albers 1.0288 and Lambert 1.0311',abs(al-1.0288)<1e-4 and abs(lc-1.0311)<1e-4,'%.5f %.5f'%(al,lc))
print('%.0fs'%(time.time()-t0)); print('FAILED '+str(bad) if bad else 'ALL CHECKS PASSED'); sys.exit(bool(bad))
