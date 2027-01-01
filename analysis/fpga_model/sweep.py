from loop import *
import sys
from concurrent.futures import ProcessPoolExecutor as X
def job(a):
    Tf,to,tc,ph,dr=a; H,g=run(True,Tf,to,tc,phase=ph,tend=.2,start="run",drift=dr); m=H[-len(H)//5:]
    return a,bool(np.ptp(m[:,0])<15 and m[:,0].min()>250),float(np.ptp(m[:,0]))
if __name__=="__main__":
    J=[(Tf,to,3.5e-5,ph*1e-6,0.) for Tf in(1e-4,5e-5,4e-5) for to in(1e-5,3e-5,5e-5) for ph in range(0,int(Tf*1e6),20)]
    J+=[(Tf,to,3.5e-5,0.,1e-3) for Tf in(1e-4,5e-5,4e-5) for to in(1e-5,3e-5,5e-5)]
    with X() as p: R=list(p.map(job,J))
    for a,ok,r in R: print(f"FPGA {a[0]*1e6:.0f} us, OPAL output after {a[1]*1e6:.0f} us, phase {a[3]*1e6:.0f}{' sweeping' if a[4] else ''}: {'stable' if ok else 'UNSTABLE'} (V swing {r:.0f} V)")
