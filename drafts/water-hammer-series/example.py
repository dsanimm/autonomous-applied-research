"""Reproduces the worked example and the typical-case figures of paper.tex. Characteristics with quadratic pipe friction."""
import numpy as np, math
g=9.81
def moc(a,L1,L2,D1,D2,V1,f,Tc,n1,n2,tend,H0=200.):
    """quadratic friction, valve outflow falls linearly over Tc. cells: n1 in pipe 1, n2 in pipe 2, equal travel time"""
    dt=L2/a/n2; assert abs(L1/a/n1-dt)<2e-4*dt*100
    A1,A2=math.pi*D1**2/4,math.pi*D2**2/4; B1,B2=a/g/A1,a/g/A2; Q0=V1*A1
    R1=f*a*dt/(2*g*D1*A1**2); R2=f*a*dt/(2*g*D2*A2**2)
    # x from reservoir: pipe 2 (n2 cells) then pipe 1 (n1 cells), flow positive towards valve
    H2=H0-R2*Q0*Q0*np.arange(n2+1); H1=H2[-1]-R1*Q0*Q0*np.arange(n1+1); Q2=np.full(n2+1,Q0);Q1=np.full(n1+1,Q0); Hv0=H1[-1]; N=int(tend/dt); out=np.empty(N)
    for k in range(N):
        t=(k+1)*dt
        Cp2=H2[:-1]+B2*Q2[:-1]-R2*Q2[:-1]*abs(Q2[:-1]); Cm2=H2[1:]-B2*Q2[1:]+R2*Q2[1:]*abs(Q2[1:])
        Cp1=H1[:-1]+B1*Q1[:-1]-R1*Q1[:-1]*abs(Q1[:-1]); Cm1=H1[1:]-B1*Q1[1:]+R1*Q1[1:]*abs(Q1[1:])
        H2=np.empty(n2+1);Q2=np.empty(n2+1);H1=np.empty(n1+1);Q1=np.empty(n1+1)
        H2[1:-1]=(Cp2[:-1]+Cm2[1:])/2; Q2[1:-1]=(Cp2[:-1]-Cm2[1:])/2/B2; H1[1:-1]=(Cp1[:-1]+Cm1[1:])/2; Q1[1:-1]=(Cp1[:-1]-Cm1[1:])/2/B1
        H2[0]=H0; Q2[0]=(H0-Cm2[0])/B2
        h=(Cp2[-1]/B2+Cm1[0]/B1)/(1/B1+1/B2); H2[-1]=H1[0]=h; Q2[-1]=Q1[0]=(Cp2[-1]-h)/B2
        Q1[-1]=Q0*max(0,1-t/Tc); H1[-1]=Cp1[-1]-B1*Q1[-1]; out[k]=H1[-1]-Hv0
    return out,dt,B1*Q0,Hv0
def step_head(z,p,q,N):
    """valve head / J on cells of length 2*delta, T1=p delta, T2=q delta, instant closure"""
    r=(z-1)/(z+1); g=np.zeros(N+p+q); o=p+q
    for k,v in ((0,1.),(q,-r),(p,r),(p+q,-1.)):
        if k<N: g[o+k]+=v
    b=min(p,q); i=0
    while i<N:
        e=min(N,i+b); g[o+i:o+e]+=r*g[o+i-q:o+e-q]+r*g[o+i-p:o+e-p]-g[o+i-p-q:o+e-p-q]; i=e
    return np.cumsum(g[o:])
def ramp(h,m):  # closure over m cells, at cell ends
    c=np.concatenate([np.zeros(1),np.cumsum(h)]); return (c[m:]-c[:-m])/m
if __name__ == '__main__':
    P=2*1207/1200
    print("DN200 (707 m, 1 m/s) fed by DN400 (500 m): head rise at the valve, m, in the first 1, 5, 90 periods; time of the 5-period peak, s")
    for Tc in (.2,2*707/1200):
        for f in (0,.02):
            o,dt,J,_=moc(1200,707,500,.2,.4,1.,f,Tc,707,500,90*P); k=[int(n*P/dt) for n in (1,5,90)]
            print(f"Tc {Tc:.2f} f {f}: J {J:.1f} rise",[round(float(o[:n].max()),1) for n in k],"at",round((int(o[:k[1]].argmax())+1)*dt,2),"lowest",round(float(o.min()),1))
    for z in (.25,9/16,4.):
        v=[]
        for ra in np.exp(np.linspace(math.log(.25),math.log(4),161)+.0007):
            q=max(1,round(600/(1+ra))); v.append(abs(step_head(z,600-q,q,3000)).max())
        print("z",z,"instant closure, |h|/J within 5 periods over 161 ratios: median",round(float(np.median(v)),2),"max",round(float(max(v)),2))
