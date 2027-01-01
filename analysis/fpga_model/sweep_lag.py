"""How much lag on the ma and mb wires (first order, mc clean, or all three) the closed loop can take."""
import loop, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor as X
def job(a):
    k,TO,Tf,to,ser,L=a; loop.TO=TO; sync=k=="sync"; L3=tuple(q*1e-6 for q in L)
    H,g=loop.run(ser,Tf,to*1e-6,3.5e-5,phase=(to*1e-6+4e-6) if sync else 0.,tend=.3,start="run",drift=0. if sync else 1e-3,lag=L3); m=H[-len(H)//5:]
    sw=np.ptp(m[:,0]); return a,bool(sw<15 and m[:,0].min()>250),float(sw),float(H[:,1].max())
if __name__=="__main__":
    lags=(0,5,10,20,30,40,60,80,100,125,150)
    G=[("separate",5e-5,5e-5,25),("separate",5e-5,5e-5,45),("sync",1e-4,1e-4,30),("separate",5e-5,2.5e-5,25)]
    J=[(*c,s,(l,l,0)) for c in G for s in(True,False) for l in lags]+[(*G[0],True,(l,l,l)) for l in lags]
    with X() as p: R=list(p.map(job,J))
    last=None
    for a,ok,sw,pk in R:
        h=f"{a[0]} OPAL {a[1]*1e6:.0f} FPGA {a[2]*1e6:.0f} out after {a[3]} {'series' if a[4] else 'parallel'} {'all three' if a[5][2] else 'ma,mb'}"
        if a[5]!=(0,0,0) and last is None: last=h
        print(f"{h} lag {a[5][0]:3d} us: {'stable' if ok else 'UNSTABLE'} swing {sw:.0f} V peak iL {pk:.0f} A")
