import sys,numpy as np,s
from v import plant_series
P0=s.plant;R0=s.R
def worst(T,ds,g,ffi=1,ffv=1,pi=1,series=(1,0)):
    m=-1e9
    for se in series:
        s.plant=plant_series if se else P0; s.R=1e30 if se else R0
        for d in ds: m=max(m,float(np.log(s.eig(T,d*T,*g,pi=pi,ffi=ffi,ffv=ffv))/T))
    s.plant=P0;s.R=R0
    return m
if sys.argv[1]=="T":
    print("SERIES load, PI on, design gains; total delay = 1 loop, and 1 loop + 100us OPAL step")
    for T in(50e-6,100e-6,150e-6,200e-6,250e-6,300e-6):
        g=(12.566,789.57*T,.08589,46.29*T)
        print(int(T*1e6),"us",[round(worst(T,[d],g,series=(1,)),1) for d in(1,min(2,1+1e-4/T))])
else:
    ffv=float(sys.argv[1]); T=3e-4; out=[]
    for ffi in(0,.5,1):
        for kc in(.5,1,2,3,4.189,6,8,12.566):
            for kv in(0,.002,.005,.01,.02,.04):
                for kiv in(2,5,10,20,46.29):
                    for kic in(0,62.83*kc,200*kc):
                        out.append((worst(T,(.67,1,1.33),(kc,kic*T,kv,kiv*T),ffi,ffv),ffi,kc,kic,kv,kiv))
    out.sort(); print("ffv",ffv,"best growth, ffi,Kc,Kic,Kv,Kiv:",*[tuple(round(float(x),4) for x in o) for o in out[:3]],sep="\n  ")
