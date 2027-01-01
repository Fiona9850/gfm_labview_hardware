"""Two fixes: (A) FPGA started by OPAL once per step (same clock), (B) smaller OPAL step, separate clocks."""
import loop, numpy as np
from concurrent.futures import ProcessPoolExecutor as X
def job(a):
    k,TO,Tf,to,ser,st=a; loop.TO=TO
    sync=k=="sync"
    H,g=loop.run(ser,Tf,to,3.5e-5,phase=(to+4e-6) if sync else 0.,tend=.3,start=st,drift=0. if sync else 1e-3,th0=0. if st=="run" else .3); m=H[-len(H)//5:]
    ok=np.ptp(m[:,0])<15 and m[:,0].min()>250
    return f"{'stable  ' if ok else 'UNSTABLE'} {k:8s} OPAL {TO*1e6:.0f} FPGA {Tf*1e6:.0f} out after {to*1e6:.0f} {'series' if ser else 'parallel'} {st}: V swing {np.ptp(m[:,0]):.0f} V {m[:,0].mean():.0f} peak iL {H[:,1].max():.0f}"
if __name__=="__main__":
    J=[("sync",1e-4,1e-4,to*1e-6,s,"run") for s in(True,False) for to in(10,30,50,60,70,90)]
    J+=[("sync",5e-5,5e-5,to*1e-6,True,"run") for to in(10,25,45)]
    J+=[("separate",5e-5,Tf,to*1e-6,s,"run") for s in(True,False) for Tf in(1e-4,5e-5) for to in(10,25,45)]
    J+=[("sync",1e-4,1e-4,3e-5,True,"zero"),("separate",5e-5,5e-5,2.5e-5,True,"zero")]
    with X() as p:
        for r in p.map(job,J): print(r)
