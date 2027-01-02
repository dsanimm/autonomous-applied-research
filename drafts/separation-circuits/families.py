# exact rational check of explicit families; routing = list of (conc destination, tail destination)
from fractions import Fraction as F
def lin(A,b):
    n=len(b); M=[r[:]+[x] for r,x in zip(A,b)]
    for i in range(n):
        j=next(k for k in range(i,n) if M[k][i]!=0); M[i],M[j]=M[j],M[i]
        iv=1/M[i][i]; M[i]=[x*iv for x in M[i]]
        for k in range(n):
            if k!=i and M[k][i]!=0:
                c=M[k][i]; M[k]=[x-c*y for x,y in zip(M[k],M[i])]
    return [r[-1] for r in M]
def solve(rt,p,f=0):
    """returns R, dR/dP, total load (sum of unit feeds per unit of circuit feed)"""
    n=len(rt); q=1-p; Q=[[F(0)]*n for _ in range(n)]; c=[F(0)]*n
    for i,(u,v) in enumerate(rt):
        for d,w in((u,p),(v,q)):
            if d=='C': c[i]+=w
            elif d!='T': Q[i][d]+=w
    I=lambda i,j:F(int(i==j))
    h=lin([[I(i,j)-Q[i][j] for j in range(n)] for i in range(n)],c)
    v=lin([[I(i,j)-Q[j][i] for j in range(n)] for i in range(n)],[F(int(i==f)) for i in range(n)])
    H=lambda d:F(1) if d=='C' else F(0) if d=='T' else h[d]
    return h[f],sum(v[i]*(H(u)-H(w)) for i,(u,w) in enumerate(rt)),sum(v)
def gated(m,g):
    U=[m+i for i in range(g)]; V=[m+g+i for i in range(g)]; rt=[]
    for i in range(m): rt.append((i+1 if i<m-1 else (U[0] if g else 'C'), i-1 if i>0 else (V[0] if g else 'T')))
    for i in range(g): rt.append((U[i+1] if i<g-1 else 'C', m-1))
    for i in range(g): rt.append((0, V[i+1] if i<g-1 else 'T'))
    return rt,(m-1)//2
def nested(r,L):
    B=lambda i:r+i*L; rt=[]
    for i in range(r): rt.append((B(0), i+1 if i<r-1 else 'C'))
    for b in range(r+1):
        for j in range(L): rt.append((B(b)+j+1 if j<L-1 else 0, B(b+1) if b<r else 'T'))
    return rt,0
def parse(s):
    g=lambda x:x if x in'CT' else int(x)
    return [tuple(g(y) for y in t.split(',')) for t in s.split()]
def root(rt,f,lo,hi,it=40):
    """bisect R=1/2 in P between lo and hi (rational); returns bracketing pair"""
    s=solve(rt,lo,f)[0]>F(1,2); assert s!=(solve(rt,hi,f)[0]>F(1,2))
    for _ in range(it):
        m=(lo+hi)/2
        if (solve(rt,m,f)[0]>F(1,2))==s: lo=m
        else: hi=m
    return lo,hi
if __name__=="__main__":
    for g in range(0,5):
        for n in range(0,5):
            m=2*n+1; rt,f=gated(m,g); R,S,T=solve(rt,F(1,2),f); e=F(1,2**g)
            assert R==F(1,2) and S==(2*n+1+g+e*n*n)/(1+e*n) and S*S<=T
            print("N",len(rt),"n",n,"g",g,"S %.4f (N+1)/2 %.1f load %.2f sqrt(load) %.3f"%(S,(len(rt)+1)/2,T,float(T)**.5))
    for r,L in((1,4),(2,3),(2,4),(3,4)):
        rt,f=nested(r,L); hi=2.0/L**(r+1) if r>1 else .5
        R=lambda q:1/(1+(1-q**r)*q*sum((1-q)**j for j in range(L))**(r+1))
        x=next(hi*i/400 for i in range(1,401) if R(hi*i/400)<=.5); a=F(round((x-hi/400)*2**30),2**30); b=F(round(x*2**30),2**30)
        lo,hi2=root(rt,f,1-b,1-a,25); p=lo; q=1-p; R_,S,T=solve(rt,p,f); s=sum(p**j for j in range(L)); assert R_==1/(1+(1-q**r)*q*s**(r+1))
        print("nested r",r,"L",L,"N",len(rt),"1-P %.6f R %.6f S %.3f (N+1)/2 %.1f log-odds slope %.3f load %.1f"%(q,R_,S,(len(rt)+1)/2,4*p*q*S,T))
