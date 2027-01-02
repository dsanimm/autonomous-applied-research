"""Checks README.md and proof.md (floating-point roots) with code written separately from run a. Needs gcc. About 3 minutes with N=6 (argument 5 stops at five units).
1. every layout up to six units: maxima of S and of the log-odds slope, with and without recycle, and no-recycle slopes at P=1/2
2. flow bound = sequential Cramer-Rao bound: (dR/dP)^2 <= T R(1-R)/(P(1-P)), on random circuits, by simulation-free linear algebra
3. two-unit figures used in the text"""
import os,sys,subprocess,tempfile
for v in("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[v]="1"
import numpy as np
here=os.path.dirname(os.path.abspath(__file__)); top=int(sys.argv[1]) if len(sys.argv)>1 else 6
off=np.array([0,1,4,8,13,17,20]); wid=np.array([1,3,4,5,4,3,1])
def need(c,m): print(("ok   " if c else "FAIL ")+m,flush=True); assert c,m
tmp=tempfile.mkdtemp(dir=here); exe=os.path.join(tmp,"enum.exe"); subprocess.check_call(["gcc","-O2","-static","-o",exe,os.path.join(here,"a_enum.c")])
want={1:(1,1,1),2:(1.463525,1.414214,1),3:(2,1.889882,1.25),4:(2.478517,2.378414,1.5),5:(3.022781,2.871746,None),6:(3.801674,3.367386,None)}
for N in range(1,top+1):
    fn=os.path.join(tmp,"k.bin"); info=subprocess.check_output([exe,str(N),fn]).split(); K=np.fromfile(fn,np.uint64); os.remove(fn)
    k=np.arange(N+1); S=[0,0]; L=[0,0]; half=0
    for q in range(0,len(K),50000):
        u=K[q:q+50000]; A=np.stack([(u>>np.uint64(off[i]))&np.uint64(2**wid[i]-1) for i in k],1).astype(float); B=np.stack([(u>>np.uint64(21+off[i]))&np.uint64(2**wid[i]-1) for i in k],1).astype(float); cy=(u>>np.uint64(42)).astype(int)
        a0,b0=A.sum(1),B.sum(1); h=((A@(4*k-2*N))*b0-(B@(4*k-2*N))*a0)/(a0+b0)**2; half=max(half,h[cy==0].max(initial=0))
        # roots of A=B in t=log(P/(1-P)): grid bracketing on both signs, then bisection (no companion matrices)
        t=np.linspace(-9,9,721); E=np.exp(np.outer(t,k-N/2)); F=(A-B)@E.T; i,j=np.nonzero(F[:,:-1]*F[:,1:]<=0)
        keep=(a0[i]>0)&(b0[i]>0)&(np.abs(F[i,j])+np.abs(F[i,j+1])>0); i,j=i[keep],j[keep]; lo,hi=t[j].copy(),t[j+1].copy(); D=(A-B)[i]; s0=np.sign(F[i,j]); s0[s0==0]=-np.sign(F[i,j+1][s0==0])
        for _ in range(45):
            m=(lo+hi)/2; f=(D*np.exp(np.outer(m,k-N/2))).sum(1); same=np.sign(f)==s0; lo=np.where(same,m,lo); hi=np.where(same,hi,m)
        W=np.exp(np.outer(lo,k-N/2)); AA,BB=A[i]*W,B[i]*W; l=(AA@k)/AA.sum(1)-(BB@k)/BB.sum(1); p=1/(1+np.exp(-lo)); s=l/(4*p*(1-p))
        for c in(0,1):
            z=cy[i]==c; S[c]=max(S[c],s[z].max(initial=0)); L[c]=max(L[c],l[z].max(initial=0))
    w=want[N]; need(abs(max(S)-w[0])<2e-6 and abs(S[0]-w[1])<2e-6 and abs(S[0]-N*2**(1/N)/2)<1e-6,"N=%d, %s layouts: max slope %.6f, no recycle %.6f"%(N,info[0].decode(),max(S),S[0]))
    need(L[0]<=N**.5+1e-9 and max(L)<=N+1e-9,"     log-odds slope: no recycle %.4f <= sqrt(N), any %.4f <= N"%(L[0],max(L)))
    need((max(S)<=(N+1)/2+1e-6)==(N<=4),"     (N+1)/2 is a ceiling: %s"%(N<=4))
    if w[2]: need(abs(half-w[2])<1e-12,"     no recycle, slope at P=1/2: %.4f"%half)
os.remove(exe); os.rmdir(tmp)
need(round(100*(1.463525/2**.5-1),1)==3.5,"two units: recycle adds 3.5%")
rng=np.random.default_rng(3); worst=0;n=0
while n<20000:
    N=rng.integers(1,9); p=rng.uniform(.03,.97); c=rng.integers(0,N+2,(N,2)); Q=np.zeros((N,N+2)); G=np.zeros((N,N+2)); r=np.arange(N)
    np.add.at(Q,(r,c[:,0]),p); np.add.at(Q,(r,c[:,1]),1-p); np.add.at(G,(r,c[:,0]),1); np.add.at(G,(r,c[:,1]),-1); M=np.eye(N)-Q[:,:N]
    if np.linalg.cond(M)>1e8: continue
    h=np.linalg.solve(M,Q[:,N]); dR=np.linalg.solve(M,G[:,N]+G[:,:N]@h)[0]; T=np.linalg.inv(M)[0].sum(); n+=1
    if 1e-6<h[0]<1-1e-6: worst=max(worst,dR**2*p*(1-p)/(T*h[0]*(1-h[0])))
need(worst<1+1e-6,"flow (sequential Cramer-Rao) bound on 20,000 random circuits: largest ratio %.6f"%worst)
print("ALL PASSED")
