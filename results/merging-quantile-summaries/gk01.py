"""Literal integer implementation of the Greenwald-Khanna (SIGMOD 2001) algorithm for eps=1/(2k).
Tuples are lists [value,g,Delta]. COMPRESS is run whenever n is a multiple of 1/(2 eps)=k (n>0)."""
import bisect

def band(delta, p):
    """GK01 bands. band 0 is Delta=p; Delta=0 is the top band;
    band a>=1 : p-2^a-(p mod 2^a) < Delta <= p-2^(a-1)-(p mod 2^(a-1))."""
    if delta == p: return 0
    if delta == 0: return 10**9
    a = 1
    while True:
        lo = p - 2**a - (p % 2**a); hi = p - 2**(a-1) - (p % 2**(a-1))
        if lo < delta <= hi: return a
        a += 1
        assert a < 200, (delta, p)

def insert(S, v, n, k):
    keys = [t[0] for t in S]
    i = bisect.bisect_right(keys, v)
    d = 0 if (i == 0 or i == len(S)) else n // k      # floor(2 eps n)
    S.insert(i, [v, 1, d])

def compress(S, n, k):
    """for i from s-2 down to 0: if band(D_i)<=band(D_{i+1}) and g*_i+g_{i+1}+D_{i+1}<2 eps n,
    delete t_i and all its descendants.  Inequality tested as k*(...)<n, exact."""
    p = n // k
    i = len(S) - 2
    while i >= 0:
        b = band(S[i][2], p)
        if b <= band(S[i+1][2], p):
            j = i; gs = S[i][1]                       # descendants: maximal run to the left of smaller band
            while j - 1 >= 0 and band(S[j-1][2], p) < b:
                j -= 1; gs += S[j][1]
            if k * (gs + S[i+1][1] + S[i+1][2]) < n:
                S[i+1][1] += gs
                del S[j:i+1]
                i = j - 1
                continue
        i -= 1

def run(stream, k):
    S = []; n = 0
    for v in stream:
        if n and n % k == 0: compress(S, n, k)
        insert(S, v, n, k); n += 1
    if n % k == 0: compress(S, n, k)
    return S, n
