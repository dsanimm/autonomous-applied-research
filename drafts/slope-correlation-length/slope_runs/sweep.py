import sys,time,json
from mc import *
Fs=[1.1,1.2,1.3,1.4,1.47,1.5,1.7,2.,2.5]
res={};t=time.time();n=8000
V1=[.2,.3,.5,1.];V2=[.2,.3,.4,.5,.6,.7,.8]
jobs=[(60,2,'sq',V1,(.5,1,2,4,8)),(60,1,'sq',V1,(.5,1,2,4)),(45,2,'exp',V2,(1,2,4)),(26.565,2,'exp',V2,(1,2,4)),(18.435,2,'exp',V2,(1,2,4)),(60,2,'exp',V1,(.5,1,2,4,8))]
for deg,D,kind,Vs,ths in jobs:
    for th in ths:
        o,a,b,_,inv=sim(deg,D,th,kind,Vs,n,seed=int(th*10))
        res[f'{deg}|{D}|{kind}|{th}']=dict(Vs=Vs,p=[[float((x<1/F).mean()) for F in Fs] for x in o])
        print(deg,D,kind,th,a,b,'V.3',[round(float((o[1]<1/F).mean()/pinf(F,.3)),3) for F in(1.1,1.3,1.5,2.)],'V.5',[round(float((o[Vs.index(.5)]<1/F).mean()/pinf(F,.5)),3) for F in(1.1,1.3,1.5,2.)],round(time.time()-t),flush=True)
        json.dump(dict(Fs=Fs,n=n,res=res),open('sweep.json','w'))
