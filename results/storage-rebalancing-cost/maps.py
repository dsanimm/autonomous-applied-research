import struct,sys,json,os
sys.path.insert(0,'scratch')
import numpy as np
def decode(fn):
    b=open(fn,'rb').read(); o=0
    def rd(f):
        nonlocal o
        v=struct.unpack_from('<'+f,b,o); o+=struct.calcsize('<'+f); return v
    magic,mb,mr,md=rd('IiIi'); assert magic==0x10000
    B={}
    for _ in range(mb):
        a,=rd('I')
        if a==0: continue
        id,typ,alg,h,w,sz=rd('iHBBII'); items=rd(f'{sz}i')
        if alg==1: iw=rd('I'); W=[iw[0]]*sz
        elif alg in(2,4): z=rd(f'{2*sz}I'); W=list(z[0::2])
        elif alg==3:
            nn,=rd('B'); z=rd(f'{nn}I'); W=[z[2*i+1] for i in range(sz)]
        elif alg==5: W=list(rd(f'{sz}I'))
        else: raise ValueError(alg)
        B[id]=dict(type=typ,items=items,w=W,weight=w)
        assert abs(sum(W)-w)<=max(4,1e-3*w), (fn,id,sum(W),w)
    rules=[]
    for _ in range(mr):
        y,=rd('I')
        if not y: continue
        ln,rs,rt,mn,mx=rd('IBBBB'); rules.append((rs,rt,mn,mx,[rd('Iii') for _ in range(ln)]))
    maps=[]
    for _ in range(3):
        n,=rd('I'); d={}
        for _ in range(n):
            k,l=rd('iI'); d[k]=b[o:o+l].decode(); o+=l
        maps.append(d)
    return B,rules,maps
def under(B,root,typ):
    out={}
    def rec(i,w):
        t=B[i]['type'] if i<0 else 0
        if t==typ: out[i]=out.get(i,0)+w; return
        if i<0 and i in B:
            for j,wj in zip(B[i]['items'],B[i]['w']): rec(j,wj)
    for j,wj in zip(B[root]['items'],B[root]['w']): rec(j,wj)
    return {i:w/65536 for i,w in out.items() if w>0}
def pps(w,k):
    w=np.asarray(w,float); n=len(w)
    if n<=k: return np.ones(n)
    cap=np.zeros(n,bool)
    while True:
        lam=(k-cap.sum())/w[~cap].sum(); new=(~cap)&(lam*w>1+1e-12)
        if not new.any(): break
        cap|=new
    p=lam*w; p[cap]=1; return p
def LB(w,k):
    w=np.sort(np.asarray(w,float))[::-1]; n=len(w); p=pps(w,k); best=(-9,0)
    Q=[pps(np.delete(w,x),k) for x in range(n)]
    for t in range(1,k+1):
        M=(1-p[:t]).sum(); g=sum(Q[x][:t].sum()-p[:t].sum() for x in range(t,n))
        best=max(best,(g-((k-t)*min(1,M)+M),t))
    return best,p
if __name__=='__main__':
    for m in sys.argv[1:]:
        B,rules,(tn,nn,rn)=decode('data/maps/'+m)
        seen=set()
        for rs,rt,mn,mx,steps in rules:
            for a,s in enumerate(steps):
                if s[0]!=1 or a+1>=len(steps): continue
                j=a+1
                while j<len(steps) and steps[j][0] not in(2,3,6,7,4): j+=1
                if j>=len(steps) or steps[j][0]==4: continue
                key=(s[1],steps[j][2])
                if key in seen or s[1]>=0: continue
                seen.add(key); W=under(B,s[1],steps[j][2]); w=sorted(W.values())[::-1]
                r=[]
                for k in (2,3):
                    if len(w)>=k+2:
                        (l,t),p=LB(w,k); r.append(f'k={k}: LB={l:.4f} (t={t}) maxpi={p[0]:.3f}')
                print(m,nn.get(s[1]),'by',tn.get(steps[j][2]),'type',rt,'numrep',steps[j][1],'n',len(w),'w',[round(x,1) for x in w][:12],r)
