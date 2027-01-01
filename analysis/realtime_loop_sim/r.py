import sys,numpy as np,inspect,s
sys.argv=["g.py","T"]
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): 
    from g import worst,P0,R0
from v import plant_series,Rs,Ls
import t0
T=3e-4;out=[]
for ffi in(0,.5):
  for kc in(1,1.5,2,2.5,3,4):
    for kv in(0,.005,.01):
      for kiv in(20,46.29,100,150,200,300):
        for kic in(200,400,600,800,1200):
          out.append((worst(T,(.67,1,1.33,1.67),(kc,kic*T,kv,kiv*T),ffi,0),ffi,kc,kic,kv,kiv))
out.sort()
for o in out[:4]: print(tuple(round(float(x),4) for x in o))
_,ffi,kc,kic,kv,kiv=out[0]; g=(kc,kic*T,kv,kiv*T)
print("removing one piece only, design gains, series / parallel worst:")
for a,b in((1,1),(0,1),(1,0),(0,0)): print("ffi",a,"ffv",b,[round(worst(T,(.67,1,1.33),(12.566,.236871,.08589,.013888),a,b,series=(q,)),1) for q in(1,0)])
base=inspect.getsource(t0.sim).replace("Iv+iO+",f"Iv+{ffi}*iO+").replace("Kc*ec+Ic+v+","Kc*ec+Ic+")
ser=base.replace("plant(h,0,load)","PS(h,0,load)").replace("G=load/R; Y=G+load/(1j*w*Ll)+1j*w*Cf","G=0; YL=load/(Rs+1j*w*Ls); Y=YL+1j*w*Cf").replace("load*v0/(1j*w*Ll)]","v0*YL]").replace("Pf=1.5*v0*v0*G;Qf=1.5*v0*v0*load/(w*Ll)","Pf=1.5*v0*v0*YL.real;Qf=-1.5*v0*v0*YL.imag")
for nm,src in(("parallel",base),("series",ser)):
    ns=dict(vars(t0));ns.update(PS=plant_series,Rs=Rs,Ls=Ls,plant=P0,R=R0);exec(src,ns)
    for d in(.67,1,1.33): print(nm,"d",d,ns["sim"](T,*g,1,d=d,tend=1.),"| miss5",ns["sim"](T,*g,1,d=d,miss=.05,tend=1.))
