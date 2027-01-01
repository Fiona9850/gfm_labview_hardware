import sys,numpy as np,s
from v import plant_series,Rs,Ls
import t0
mode=sys.argv[1]
class C: pass
# series-load: load inductor current is the whole iO, so G=0
def eigs(T,d,g,pi,ld):
    s.plant=plant_series; R0=s.R; s.R=1e30
    try: return np.log(s.eig(T,d*T,*g,pi=pi,load=ld))/T
    finally: s.R=R0
print(mode)
if mode=="eig":
    print("series R",Rs,"L",Ls)
    for ld in(1.2,1,.7,.5,.3):
      for k,(T,*g) in t0.sets.items():
        print(ld,k,*[("PI" if pi else "P ")+str([round(float(eigs(T,f,g,pi,ld)),1) for f in(.33,.67,1,1.33,1.67)]) for pi in(1,0)])
else:
    s.plant=plant_series
    k=mode; T,*g=t0.sets[k]
    # patch time sim for series load
    import inspect
    src=inspect.getsource(t0.sim).replace("plant(h,0,load)","PS(h,0,load)").replace("G=load/R; Y=G+load/(1j*w*Ll)+1j*w*Cf","G=0; YL=load/(Rs+1j*w*Ls); Y=YL+1j*w*Cf").replace("load*v0/(1j*w*Ll)]","v0*YL]").replace("Pf=1.5*v0*v0*G;Qf=1.5*v0*v0*load/(w*Ll)","Pf=1.5*v0*v0*YL.real;Qf=-1.5*v0*v0*YL.imag")
    ns=dict(vars(t0)); ns.update(PS=plant_series,Rs=Rs,Ls=Ls); exec(src,ns)
    for pi in(0,1):
        for d in(1.0,1.33):
            print(" ","PI" if pi else "P","d",d,"|",ns["sim"](T,*g,pi,d=d,tend=.6),"| miss5:",ns["sim"](T,*g,pi,d=d,miss=.05,tend=.6))
