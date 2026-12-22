"""Exact rational box cover proving G(rho,c) = E[((x - rho J)^+)^2] - (T/2)^2 >= 0 for rho in [1/2,1), 0<c<=2,
T = (1-rho) + rs(rho) c,  x = 1+c-rho-T/2,  J geometric on {0,1,..} with mean c, rs = 1/(1-rho) - 2/eta,
rho = (1-exp(-eta))/eta.  G>=0 is the condition Theta >= T, i.e. formula (3.4) of Chen-Whitt (2020) is an upper bound.
rs is decreasing in rho (proof.md, section 6).  Only Fractions are used."""
import sys
from fractions import Fraction as F
D=10**15
def dn(x): return F(x.numerator*D//x.denominator,D)
def up(x): return -dn(-x)
def E(k,eta,terms=30):
    """enclosure of int_0^1 (1-s)^k e^{-eta s} ds, k=1,2 : sum (-eta)^n k!/(n+k+1)! ; alternating, decreasing terms for eta<=2"""
    from math import factorial as f
    s=F(0)
    for n in range(terms): s+=F((-1)**n*f(k)*1,f(n+k+1))*eta**n
    t=F(f(k),f(terms+k+1))*eta**terms
    return dn(s-t),up(s+t)
def data(eta):  # enclosures of rho and rs at eta
    a,b=E(1,eta),E(2,eta)        # 1-rho = eta*E1 ; rs = E2/E1
    return (1-eta*a[1],1-eta*a[0]),(b[0]/a[1],up(b[1]/a[0]))
def box(e1,e2,c1,c2):            # eta in [e1,e2] (rho decreasing in eta), c in [c1,c2]
    rho_hi=data(e1)[0][1] if e1>0 else F(1); (rl,_),(_,rs)=data(e2)
    x=(1-rho_hi)/2+(1-rs/2)*c1; T2=(1-rl)/2+rs/2*c2
    p=1/(1+c2); q=1-p; tot=F(0); j=0; w=p
    while x-j*rho_hi>0: tot+=w*(x-j*rho_hi)**2; w*=q; j+=1
    return tot-T2*T2>=0
top=F(8,5); assert data(top)[0][1]<F(1,2)      # eta<=8/5 covers rho>=1/2
cnt=0
def cover(e1,e2,c1,c2,d=0):
    global cnt
    if box(e1,e2,c1,c2): cnt+=1; return True
    if d>16: print('uncovered',float(e1),float(e2),float(c1),float(c2)); return False
    if (e2-e1)/top>(c2-c1)/2: m=(e1+e2)/2; return cover(e1,m,c1,c2,d+1) and cover(m,e2,c1,c2,d+1)
    m=(c1+c2)/2; return cover(e1,e2,c1,m,d+1) and cover(e1,e2,m,c2,d+1)
ok=cover(F(0),top,F(9,10),F(2)); print('boxes for 0.9<=c<=2:',cnt,ok)
# 0<c<=0.9: h(c)=e+(1-rs/2)c - sqrt(1+c)(e+rs c/2) is concave with h(0)=0 (needs e<=rs/2), so h(0.9)>=0 suffices.
s=F(1378404876,10**9); assert s*s>=F(19,10); c=F(9,10); N=400; ok2=True
for i in range(N):
    a,b=top*F(i,N),top*F(i+1,N); hi=data(a)[0][1] if i else F(1); (rl,_),(_,rs)=data(b)
    e_hi=(1-rl)/2; ok2&= e_hi*(1-s)+(1-rs/2)*c-s*rs/2*c>=0 and e_hi<=F(1,3)
print('h(0.9)>=0 on',N,'intervals:',ok2)
sys.exit(0 if ok and ok2 else 1)
