import gzip,lzma,struct
from array import array
def text(p,col=0):
    op=gzip.open if p.endswith('.gz') else lzma.open
    out=[]
    with op(p,'rt',errors='replace') as f:
        for l in f:
            w=l.split()
            if w and w[0]!='*': out.append(w[col])
    return out
def binary(p,code):
    op=gzip.open if p.endswith('.gz') else lzma.open
    b=op(p,'rb').read();a=array(code[1]);n=a.itemsize;a.frombytes(b[:len(b)//n*n])
    if code[0]=='>': a.byteswap()
    return a.tolist()
def dense(r):
    d={};return [d.setdefault(x,len(d)) for x in r]
