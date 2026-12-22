"""Line-by-line port of Apache Spark master QuantileSummaries (insert buffer, compressImmut, merge).
Tuples (value,g,delta). Source saved in data/QuantileSummaries.scala."""
import math
HEAD=50000
class QS:
    def __init__(s,eps,sampled=(),count=0): s.eps=eps; s.sampled=list(sampled); s.count=count
def flush(q,buf):
    """withHeadBufferInserted"""
    if not buf: return q
    cc=q.count; out=[]; si=0; smp=q.sampled; srt=sorted(buf); L=len(srt)
    for oi,x in enumerate(srt):
        while si<len(smp) and smp[si][0]<=x: out.append(smp[si]); si+=1
        cc+=1
        d=0 if (not out or (si==len(smp) and oi==L-1)) else math.floor(2*q.eps*cc)
        out.append((x,1,d))
    out+=smp[si:]
    return QS(q.eps,out,cc)
def compress_immut(cur,thr):
    if not cur: return []
    res=[]; hv,hg,hd=cur[-1]
    for i in range(len(cur)-2,0,-1):
        v,g,d=cur[i]
        if g+hg+hd<thr: hg+=g
        else: res.append((hv,hg,hd)); hv,hg,hd=v,g,d
    res.append((hv,hg,hd))
    if cur[0][0]<=hv and len(cur)>1: res.append(cur[0])
    res.reverse(); return res
def build(data,eps,compress_threshold=10000):
    q=QS(eps); 
    for a in range(0,len(data),HEAD):
        chunk=data[a:a+HEAD]; q=flush(q,chunk)
        if len(chunk)==HEAD and len(q.sampled)>=compress_threshold:
            q=QS(eps,compress_immut(q.sampled,2*eps*q.count),q.count)
    return QS(eps,compress_immut(q.sampled,2*eps*q.count),q.count)
def merge(a,b):
    if b.count==0: return a
    if a.count==0: return b
    A,B=a.sampled,b.sampled; e=max(a.eps,b.eps); n=a.count+b.count
    da=math.floor(2*b.eps*b.count); db=math.floor(2*a.eps*a.count)
    i=j=0; m=[]
    while i<len(A) and j<len(B):
        if A[i][0]<B[j][0]:
            v,g,d=A[i]; i+=1; m.append((v,g,d+da) if j>0 else (v,g,d))
        else:
            v,g,d=B[j]; j+=1; m.append((v,g,d+db) if i>0 else (v,g,d))
    m+=A[i:]; m+=B[j:]
    return QS(e,compress_immut(m,2*e*n),n)
