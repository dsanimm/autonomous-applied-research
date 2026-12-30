import numpy as np,time; from fem import *
# glacier: |x|<=L; flat floor |x|<=F at H0, smooth rise to crest H1, then down to 0 at L with finite slope
F,W,H0,H1,L=300.,900.,300.,600.,3000.
def sm(t): t=np.clip(t,0,1); return t**4*(35-84*t+70*t*t-20*t**3)
def dsm(t): t=np.clip(t,0,1); return 140*t**3*(1-t)**3
def s0(x):
    r=abs(x); return np.where(r<F+W,H0+(H1-H0)*sm((r-F)/W),H1*np.cos(np.pi/2*np.clip((r-F-W)/(L-F-W),0,1)))
def ds0(x):
    r=abs(x); return np.sign(x)*np.where(r<F+W,(H1-H0)*dsm((r-F)/W)/W,-H1*np.pi/2/(L-F-W)*np.sin(np.pi/2*np.clip((r-F-W)/(L-F-W),0,1)))
