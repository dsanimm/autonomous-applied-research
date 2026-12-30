"""tau-omega model (Ts=Tc=1 unless scaled), Q-h roughness, Fresnel, soil mixing models."""
import numpy as np
def fresnel(eps,th):
    c=np.cos(th);S=np.sin(th)**2;q=np.sqrt(np.asarray(eps)-S+0j)
    H=abs((q-c)/(q+c))**2; return H, H*abs((c*q-S)/(c*q+S))**2
def rough(H,V,s,Q): return s*((1-Q)*H+Q*V), s*((1-Q)*V+Q*H)
def tb(r,g,w):  # brightness temperature / T, paper's Eqs 1-2
    e=1-r; return e*g+(1-w)*(1-g)+(1-w)*(1-g)*(1-e)*g
def g_pan(eH,eV,tH,tV,w):
    a=1-w; return (np.sqrt(w*w+4*a*(tV-tH)/(eV-eH))-w)/(2*a)
def g_mee(eH,eV,tH,tV,w):
    M=(tV-tH)/(tV+tH);d=.5*w/(1-w);a=.5*((eV-eH)/M-(eV+eH));return 1/(a*d+np.sqrt((a*d)**2+a+1))
def g_new(eH,eV,tH,tV,w):
    return np.sqrt(np.maximum((eH*tV-eV*tH)/((1-w)*(eV-eH))+1,0))
def Mfun(eps,th): # sharp local constant, real eps
    c=np.cos(th);S=np.sin(th)**2;q=np.sqrt(eps-S)
    return ((q+c)/(q-c))**2*(1-4*c*q*(c*q+S)/((q*q-c*c)*(c*q-S)))
def water(f,T): # free water Debye (Klein-Swift / Ulaby), T in C, f in Hz
    ew0=88.045-.4147*T+6.295e-4*T**2+1.075e-5*T**3
    t=(1.1109e-10-3.824e-12*T+6.938e-14*T**2-5.096e-16*T**3) # 2*pi*tau
    return ew0,t
def dobson(m,f=10.65e9,T=20,sand=.4,clay=.2,rb=1.3):
    al=.65;rs=2.664;es=(1.01+.44*rs)**2-.062
    b1=1.2748-.519*sand-.152*clay;b2=1.33797-.603*sand-.166*clay
    sg=-1.645+1.939*rb-2.25622*sand+1.594*clay if f>1.4e9 else .0467+.2204*rb-.4111*sand+.6614*clay
    sg=max(sg,0);e0,t=water(f,T);mm=np.maximum(m,1e-9)
    e1=4.9+(e0-4.9)/(1+(t*f)**2); e2=t*f*(e0-4.9)/(1+(t*f)**2)+sg/(2*np.pi*8.854e-12*f)*(rs-rb)/(rs*mm)
    re=(1+rb/rs*(es**al-1)+mm**b1*e1**al-mm)**(1/al); im=(mm**b2*e2**al)**(1/al)
    return re-1j*im
def mironov(m,clay=.2,f=1.4e9):
    C=clay*100;nd=1.634-.539e-2*C+.2748e-4*C*C;kd=.03952-.04038e-2*C;mt=.02863+.30673e-2*C
    def nk(e0,t,s):
        x=2*np.pi*f*t;e1=4.9+(e0-4.9)/(1+x*x);e2=(e0-4.9)/(1+x*x)*x+s/(2*np.pi*8.854e-12*f)
        z=np.sqrt(e1+1j*e2);return z.real,z.imag
    nb,kb=nk(79.8-85.4e-2*C+32.7e-4*C*C,1.062e-11+3.45e-14*C,.3112+.467e-2*C)
    nu,ku=nk(100,8.5e-12,.3631+1.217e-2*C)
    lo=np.minimum(m,mt);hi=np.maximum(m-mt,0)
    return ((nd+(nb-1)*lo+(nu-1)*hi)-1j*(kd+kb*lo+ku*hi))**2
