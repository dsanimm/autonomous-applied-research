# Exact check of every instance in proof.md plus the n<=4 computation. About a minute. Exit code nonzero on failure.
import os
for k in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
from fractions import Fraction as Fr
import itertools,sys
def cover(n,s):
    F=(1<<n)-1;c=[0]+[10**9]*F
    for S in range(1,F+1):
        low=S&-S;c[S]=min(w+c[S&~T] for T,w in s if T&low)
    return c
def rank(rows):
    A=[[Fr(v) for v in r] for r in rows];r=0
    for j in range(len(A[0])):
        k=next((i for i in range(r,len(A)) if A[i][j]),None)
        if k is None: continue
        A[r],A[k]=A[k],A[r]
        for i in range(r+1,len(A)):
            f=A[i][j]/A[r][j]
            if f:A[i]=[a-f*b for a,b in zip(A[i],A[r])]
        r+=1
    return r
def need(t,msg):
    if not t: print('FAIL',msg);sys.exit(1)
def cert(n,c,x,e,lam,total):
    """lam>0 balanced on proper sets, all tight at excess e, no proper set above e, full rank => x is the unique minimiser of the largest excess among vectors of this total"""
    F=(1<<n)-1;v=[[S>>i&1 for i in range(n)] for S in range(F+1)];X=lambda S:sum(a for a,b in zip(x,v[S]) if b)
    need(sum(x)==total,'total');need(all(l>0 and 0<S<F for S,l in lam.items()),'weights')
    need(all(sum(l*v[S][i] for S,l in lam.items())==1 for i in range(n)),'balance')
    need(all(X(S)-c[S]==e for S in lam),'tight');need(all(X(S)-c[S]<=e for S in range(1,F)),'max excess');need(rank([v[S] for S in lam])==n,'rank')
def mono_sub(n,c):
    F=(1<<n)-1
    need(all(c[S]<=c[S|1<<i] for S in range(F+1) for i in range(n)),'monotone')
    for U in range(F+1):
        T=U
        while T: need(c[U]<=c[T]+c[U^T],'subadditive');T=(T-1)&U
bits=lambda T:sum(1<<i for i in T)
# Theorem 1, family A: p=0, a=1, b=2, leaves 3..m+2
for m in range(6,10):
    n=m+3;F=(1<<n)-1;s=[(6|1<<(3+i),8) for i in range(m)]+[(F^2,m+2),(F^4,m+2)]+[(F^(1<<(3+i)),m+6) for i in range(m)]+[(1,m-2)]
    c=cover(n,s);need(c[F]==m+10 and c[1]==m-2 and c[F^1]==m+10,'costs A');mono_sub(n,c) if n<11 else None
    g=Fr(1,3*m);lam={6|1<<(3+i):g for i in range(m)};lam.update({F^(1<<(3+i)):g for i in range(m)});lam[F^2]=lam[F^4]=Fr(1,3)
    cert(n,c,[0,5,5]+[1]*m,3,lam,c[F]);cert(n,c,[m-2,4,4]+[0]*m,0,lam,m+6)
print('family A ok (m=6..9)')
# Theorem 1, family B: p=0, q=1, leaves 2..m+1
for m in range(3,9):
    n=m+2;F=(1<<n)-1;s=[(2|1<<(2+i),6) for i in range(m)]+[(F^(1<<i),4*m-2) for i in range(1,n)]+[(1,m-2)]
    c=cover(n,s);need(c[F]==4*m+4 and c[1]==m-2,'costs B');mono_sub(n,c)
    g=Fr(1,2*m);lam={2|1<<(2+i):g for i in range(m)};lam.update({F^(1<<(2+i)):g for i in range(m)});lam[F^2]=Fr(1,2)
    cert(n,c,[0]+[4]*(m+1),2,lam,c[F]);cert(n,c,[m-2]+[3]*(m+1),0,lam,4*m+1)
print('family B ok (m=3..8; 5 players at m=3)')
# Theorem 2: unit costs, 7 players
T=[{1,5,6},{3,5,6},{0,2,3,5},{0,4,6},{1,2,4},{0,1,3,4}]
n=7;F=127;c=cover(n,[(bits(t),1) for t in T]);need(c[F]==3,'c(P)');mono_sub(n,c);h=Fr(1,2);u=Fr(1,10)
lam={F^(1<<i):k*u for i,k in((0,2),(1,2),(2,1),(4,2),(6,1))};lam[bits({0,1,2,4,6})]=u
for t in({1,5,6},{0,2,3,5},{0,4,6},{1,2,4},{0,1,3,4}):lam[bits(t)]=u
cert(n,c,[h,h,h,0,h,h,h],h,lam,3)
t6=Fr(1,6);y=[1*t6,2*t6,3*t6,2*t6,1*t6,0*t6,4*t6]
# {1,5,6},{3,5,6},{0,2,3,5} weigh 7/6 on player 5: move 1/6 from {1,5,6} to {1,6}
lam={bits({1,5,6}):t6,bits({1,6}):t6,bits({3,5,6}):2*t6,bits({0,2,3,5}):h,bits({0,4,6}):2*t6,bits({1,2,4}):h,bits({0,1,3,4}):t6}
cert(n,c,y,0,lam,Fr(13,6));need(y[3]==Fr(1,3),'value')
print('unit-cost example ok')
# independent floating point computation by sequential linear programs
import numpy as np
from fam import nucl
a=nucl(7,c,0)[1];b=nucl(7,c,1)[1];need(abs(a[3])<1e-7 and abs(b[3]-1/3)<1e-7,'SLP unit')
import fam2
k,cc=fam2.game(6);a=nucl(k,cc,0)[1];b=nucl(k,cc,1)[1];need(abs(a[0])<1e-7 and abs(b[0]-4)<1e-7,'SLP A')
print('sequential LP agrees')
import small4
need([len([C for C in small4.circuits(j,[(1<<j)-1],range(1,(1<<j)-1))]) for j in(2,3,4)]==[1,5,41],'minimal balanced collections')
need([len(small4.branches(j,0)) for j in(2,3,4)]==[1,14,1652],'branch counts')
need(small4.run(),'n<=4')
# control: the same linear program must find a positive gap at five players. b = the seven tight sets of family B at m=3, as bit masks
b=[(6,10,18,15,23,27,29)];g=small4.solve(5,b,b,0)[0];need(abs(g-1/16)<1e-9,'control');print('control, five players: gap',g)
print('ALL OK')
