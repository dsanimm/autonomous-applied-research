import numpy as np
from fam import nucl
def game(m,singles=True):
    # 0=p,1=a,2=b,3..m+2 leaves
    n=m+3;F=(1<<n)-1;s=[(6|1<<(3+i),8) for i in range(m)]+[(F^2,m+2),(F^4,m+2)]+[(F^(1<<(3+i)),m+6) for i in range(m)]+[(1,m-2)]
    c=[0]+[10**9]*F
    for S in range(1,F+1):
        low=S&-S;c[S]=min(w+c[S&~T] for T,w in s if T&low)
    return n,c
if __name__=='__main__':
    for m in (6,7,8):
        n,c=game(m);print(m,n,c[-1],c[1],'others',c[(1<<n)-2],nucl(n,c,0)[1].round(6)[:5],nucl(n,c,1)[1].round(6)[:5],flush=True)
