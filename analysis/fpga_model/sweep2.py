import loop, numpy as np
from concurrent.futures import ProcessPoolExecutor as X
def job(a):
    n,TO,Tf,to,ser,PL,QL,st=a; loop.TO=TO; loop.PL,loop.QL=PL,QL
    H,g=loop.run(ser,Tf,to,3.5e-5,tend=.25,start=st,drift=1e-3,th0=0. if st=="run" else .3); m=H[-len(H)//5:]
    ok=np.ptp(m[:,0])<15 and m[:,0].min()>250
    return f"{'stable  ' if ok else 'UNSTABLE'} OPAL step {TO*1e6:.0f}, output after {to*1e6:.0f}, FPGA {Tf*1e6:.0f} us, {'series' if ser else 'parallel'} {PL/1e3:.1f} kW, start {st}: V swing {np.ptp(m[:,0]):.0f}, V {m[:,0].mean():.0f}, peak iL {H[:,1].max():.0f} A, f {m[:,2].mean():.3f}"
if __name__=="__main__":
    J=[]
    for Tf in(1e-4,5e-5,4e-5,2.5e-5): 
        for to in(2.5e-5,5e-5): J.append(("",5e-5,Tf,to,True,9e3,2e3,"run"))
    for to in(1e-5,2e-5,3e-5,4e-5): J.append(("",1e-4,4e-5,to,True,8.1e3,1.4e3,"run")); J.append(("",1e-4,2.5e-5,to,True,8.1e3,1.4e3,"run"))
    for st in("run","zero"):
        for ser in(True,False): J.append(("",1e-4,4e-5,2e-5,ser,9e3,2e3,st))
    with X() as p:
        for r in p.map(job,J): print(r)
