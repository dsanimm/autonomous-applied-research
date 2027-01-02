import json
from mc import *
d=json.load(open('sweep.json'));Fs=d['Fs']
pub={('45','1.25'):None}
print('vcrit at which P(theta)=Pinf, by F')
for k,v in d['res'].items():
    deg,D,kind,th=k.split('|')
    if len(v['Vs'])<7: continue
    row=[]
    for F in(1.47,1.7):
        i=Fs.index(F);r=[v['p'][m][i]-pinf(F,V) for m,V in enumerate(v['Vs'])];c=None
        for m in range(len(r)-1):
            if r[m]<0<=r[m+1]:c=v['Vs'][m]+(v['Vs'][m+1]-v['Vs'][m])*(-r[m])/(r[m+1]-r[m])
        row.append(c and round(c,3))
    print(k,row)
# near-tie formula, 60 deg D=2
f=1/np.tan(np.radians(60));
def two(deg,D):
    f=max(1/np.tan(np.radians(deg)),1e-12);P,N,_=family(deg,D,30,30,40,3.5)
    t=(P[:,0]==0)&(P[:,1]==0);b=P[:,0]<-.3;i=np.where(t)[0][N[t].argmin()];j=np.where(b)[0][N[b].argmin()]
    g=[];
    for q in(i,j):
        x,y=pts(*P[q]);m=np.array([x@GW,y@GW]);g.append((N[q],m,((x-m[0])**2+(y-m[1])**2)@GW))
    return g
for deg,D in((90,2),(60,2),(53,2),(45,2)):
    a,b=two(deg,D);dm=np.hypot(*(a[1]-b[1]));gap=abs(np.log(b[0]/a[0]));print(deg,D,'1/N toe %.4f base %.4f'%(1/a[0],1/b[0]),'dm %.3f'%dm,'gap %.4f'%gap,'g2',round(a[2],2),round(b[2],2))
    for V in(.3,.5):
        sg=np.sqrt(np.log(1+V*V))
        for F in(1.3,1.5,2.0):
            b0=np.log(F)/sg-sg/2;h=norm.pdf(b0)/norm.sf(b0);o=[]
            for th in(1,2,4,8,16):
                e=1/th**2;s=dm*np.sqrt(2*e);dl=gap/sg/s;lo=a if a[0]<b[0] else b
                o.append(round(h*(s*(norm.pdf(dl)-dl*norm.sf(dl))-e*(b0+sg)*lo[2]),3))
            print('  V',V,'F',F,'two-path excess theta 1,2,4,8,16:',o)
