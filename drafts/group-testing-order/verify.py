"""Exact-rational check of both theorems and the fixed-list corollary. Exit 1 on failure."""
import random,sys,itertools,time
from fractions import Fraction as Fr
from dp import full,pairs
from static import gpta,best
from rule import rule_cost,sorted_cost
t0=time.time(); random.seed(20270101)
def die(m): print('FAIL',m); sys.exit(1)
def cond(s): # s sorted decreasing
    return s[0]*s[1]<Fr(1,2) and s[-2]*(1+s[-1])>1
def sample(n,wide):
    while True:
        q=[Fr(x,10000) for x in random.sample(range(6181,7072),n)]
        if wide:
            if random.random()<.7: q[0]=Fr(random.randint(7100,8000),10000)
            if random.random()<.7: q[1]=Fr(random.randint(4200,6180),10000)
            if len(set(q))<n: continue
        q.sort(reverse=True)
        if cond(q): return q
tot=0
for wide in (False,True):
    for n,r in ((2,40),(3,80),(4,60),(5,30),(6,15),(7,5),(8,1)):
        out=0
        for _ in range(r):
            q=sample(n,wide); out+=q[0]>Fr(70710,100000) and q[0]**2>Fr(1,2) or q[-1]*(1+q[-1])<1
            E,f,G=full(q); tot+=1
            for U in range(1,1<<n):
                idx=[i for i in range(n) if U>>i&1]; k=len(idx)   # idx[0] best
                if E[U]!=rule_cost([q[i] for i in idx]): die(('value',q,U))
                if k>=2:
                    want={(1<<idx[0])|(1<<idx[1])} if k==2 else {(1<<idx[i])|(1<<idx[k-2]) for i in range(k//2)}
                    if set(f[U])!=want: die(('first pairs',q,U,f[U]))
                    for A in want:   # the better unit must be tested first, strictly
                        b,c=[i for i in idx if A>>i&1]; B=U^A
                        one=Fr(1); lead=lambda s,t:G[1<<s,B|1<<t]+q[s]*G[1<<t,B]
                        if not lead(b,c)<lead(c,b): die('leader')
        print('full nested optimum = rule, first-pair set exact:', 'wide' if wide else 'interval','N',n,'cases',r,'with a unit outside',out,flush=True)
# ties and near-boundary values
for n,v in ((5,(6181,7071)),(6,(6181,7071)),(6,(6500,)),(7,(6181,7071))):
    for _ in range(6):
        q=[Fr(random.choice(v),10000) for _ in range(n)]
        if full(q)[0][-1]!=rule_cost(q): die('ties')
# fixed lists
for n,r in ((4,20),(5,15),(6,5)):
    L={4:(1,3,2,4),5:(1,4,2,3,5),6:(1,5,2,4,3,6)}[n]
    for _ in range(r):
        q=sample(n,False)
        if gpta(q,[i-1 for i in L])!=rule_cost(q): die('list')
q=[Fr(x,100) for x in (68,67,66,65,64,63,62)]
b,o=best(q); e=full(q)[0][-1]
if not (b>e==rule_cost(q)): die('counterexample')
print('N=7 q=.68..62: best of 5040 lists',float(b),'optimal nested',float(e),'gap',b-e,'=',float(b-e),'list',[i+1 for i in o])
for _ in range(3):
    q=sample(7,False)
    if best(q)[0]<=rule_cost(q): die('N=7 list')
print('Malinovsky example',float(rule_cost([Fr(x,100) for x in (68,65,62,62)])))
# algebra in the proof, random exact points
for _ in range(200):
    x,y,w,z=sorted((Fr(random.randint(1,999),1000) for _ in range(4)),reverse=True)
    W2=lambda a,b:a+a*b-1
    W3=lambda a,b,c:a+a*b-1+(1-a)*W2(b,c)
    D=x+x*w-1+x*W2(y,z)+(1-x)*W3(y,w,z)
    if D!=y+y*w-1+y*W2(x,z)+(1-y)*W3(x,w,z): die('tie N4')
    if D-(x+x*y-1+x*W2(w,z)+(1-x)*W3(y,w,z))!=x*z*(y-w): die('12')
    if D-(w+w*z-1+w*W2(x,y)+(1-w)*W3(x,y,z))!=(y-w)*(1-x)+y*(1-x)*(w-z)+x*z*(y-w): die('34')
print('PASS',tot,'random cases',round(time.time()-t0,1),'s')
