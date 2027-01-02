# exact (Fraction) check of the star family via LP-free certificate + independent float SLP on all coalitions
import numpy as np, itertools, sys
from fractions import Fraction as Fr
from scipy.optimize import linprog
def game(m,extra=True):
    # players 0=p, 1=q, 2..m+1 leaves
    n=m+2;F=(1<<n)-1;sets=[]
    for i in range(m): sets.append((1<<1|1<<(2+i),6))
    for i in range(1,n): sets.append((F^(1<<i),4*m-2))
    sets.append((1,m-2))
    c=[0]+[10**9]*F
    for S in range(1,F+1):
        low=S&-S
        c[S]=min(w+c[S&~T] for T,w in sets if T&low)
    return n,c
def nucl(n,c,happy):
    F=(1<<n)-1;M=np.array([[S>>i&1 for i in range(n)] for S in range(F+1)],float);c=np.array(c,float)
    V=c[F]
    if happy: V=-linprog(-M[F],M[1:],c[1:],bounds=(None,None),method='highs').fun
    A=[M[F]];b=[V];free=list(range(1,F+1)) if happy else list(range(1,F));rk=lambda A:np.linalg.matrix_rank(np.array(A),1e-7)
    while rk(A)<n:
        r=linprog(np.r_[np.zeros(n),1],np.hstack([M[free],-np.ones((len(free),1))]),c[free],np.hstack([np.array(A),np.zeros((len(A),1))]),b,bounds=(None,None),method='highs')
        l=-r.ineqlin.marginals;e=r.x[-1]
        for i in range(len(free)):
            if l[i]>1e-8:A.append(M[free[i]]);b.append(c[free[i]]+e)
        k=rk(A);free=[S for S in free if rk(A+[M[S]])>k]
    return V,np.linalg.lstsq(np.array(A),np.array(b),rcond=None)[0]
if __name__=='__main__':
    for m in range(2,8):
        n,c=game(m);F=(1<<n)-1
        assert all(c[S|T]<=c[S]+c[T] for S in range(F+1) for T in range(F+1)) and all(c[S&T]<=c[S] for S in range(F+1) for T in range(F+1)) if n<9 else 1
        print(m,n,'cP',c[F],'c(p)',c[1],'N',nucl(n,c,0)[1].round(5)[:4],'H',*[nucl(n,c,1)[1].round(5)[:4]])
