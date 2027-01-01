"""Closed loop: OPAL plant (100 us steps, average inverter, LC filter, RL load) with the fixed-point FPGA controller in between.
Separate clocks: OPAL reads the AO at the start of its step and puts the new outputs out t_out later; the FPGA reads, needs t_calc, then writes."""
import numpy as np, math, sys
from gfm_lv import GFM
from gfm_fpga import Lf,Rf,w0,wpw,kiv,kic
from fx import T as TT
Cs=6.6e-6; PL,QL,V=9e3,2e3,415*math.sqrt(2/3); TO=1e-4
def expm(M):
    n=12;A=M/2**n;E=np.eye(len(M),dtype=complex);X=E.copy()
    for k in range(1,14):X=X@A/k;E=E+X
    for _ in range(n):E=E@E
    return E
def plant(series,load=1.):
    if series: Z=1.5*V*V/(PL-1j*QL)/load; G,R,L=0,Z.real,Z.imag/w0
    else: G,R,L=PL*load/(1.5*V*V),0,1.5*V*V/(QL*load)/w0
    M=np.zeros((4,4),complex); M[:3,:3]=[[-Rf/Lf,-1/Lf,0],[1/Cs,-G/Cs,-1/Cs],[0,1/L,-R/L]]; M[0,3]=1/Lf; E=expm(M*TO); return E[:3,:3],E[:3,3],G
a=np.exp(2j*np.pi/3)
abc=lambda x:[x.real,(x*a.conjugate()).real,(x*a).real]
def cnt(v,rng): return max(0,min(4095,round(v/5*4096))) if rng==5 else max(-2048,min(2047,round(v/20*4096)))
def run(series=True,Tf=1e-4,t_out=3e-5,t_calc=3.5e-5,phase=0.,drift=2e-5,tend=.4,pi=True,start="zero",th0=0.,load2=None,kw={},pi_at=0.,lag=(0.,0.,0.),part=1.):
    """lag: time constant in s of the ma, mb, mc wires between the FPGA output and the OPAL input; part: share of each step that lags, the rest arrives at once"""
    A,B,G=plant(series); r=Tf/1e-4
    g=GFM(pi=pi,**dict(dict(kf=wpw*Tf,kth=Tf/math.pi,kiv=kiv*Tf,kic=kic*Tf),**kw)); g.reset(th0); g.pi=pi and pi_at==0
    Y=(1/(plant_z(series))); x=np.zeros(3,complex)
    if start=="run":
        v=V*(-1j); iO=v*Y; x=np.array([iO+1j*w0*Cs*v,v,iO if series else iO-G*v])
    m=np.zeros(3); aov=[2.5]*3; wv=[2.5]*3; tw=0.; out=None; ev=[]; tf=phase; n=0; H=[]
    ao_t=None; pend=[]
    y_cur=(x[0],x[1],G*x[1]+x[2])
    def wire(t):
        nonlocal tw
        for q in range(3): wv[q]=aov[q] if lag[q]<=0 else aov[q]+(wv[q]-aov[q])*math.exp(-(t-tw)/lag[q])
        tw=t
    while n*TO<tend:
        t0=n*TO; wire(t0)
        # all FPGA events inside [t0,t0+TO): OPAL output changes at t0+t_out
        u=sum(max(-1,min(1,((part*q+(1-part)*aov[k] if lag[k]>0 else q)-2.5)*.4))*a**k for k,q in enumerate(wv))*2/3*400     # OPAL reads the AO lines at t0
        y_new=(x[0],x[1],G*x[1]+x[2])
        while True:
            c=[e for e in(tf,pend[0][0] if pend else 1e9)]; te=min(c)
            if te>=t0+TO: break
            if pend and pend[0][0]<=tf: wire(max(tw,pend[0][0])); aov=pend.pop(0)[1]; continue
            iL,vc,iO=y_new if tf>=t0+t_out else y_cur
            va=abc(vc); ll=[va[0]-va[1],va[1]-va[2],va[2]-va[0]]; il=abc(iL); io=abc(iO)
            raw=[cnt(q/586.9+2,5) for q in ll]+[cnt(il[0]/19.674+2,5),cnt(il[1]/19.674+2,20),cnt(il[2]/19.674+2,20)]+[cnt(q/19.674+2,5) for q in io]
            if pi and tf>=pi_at: g.pi=True
            ao=g.step(raw); pend.append((tf+t_calc,[q/4096*5 for q in ao])); tf+=Tf*(1+drift)
        if load2 and n==int(load2[0]/TO): A,B,G=plant(series,load2[1])
        x=A@x+B*u; y_cur=y_new; n+=1; H.append((abs(x[1]),abs(x[0]),g.o["W"]/2/math.pi,g.o["P_f"],g.o["Q_f"],abs(u)/400,g.o["Vd_ref"]))
        if abs(x[1])>5e3: break
    return np.array(H),g
def plant_z(series):
    return 1.5*V*V/(PL-1j*QL)
def say(tag,H,g):
    m=H[-len(H)//5:]; f=lambda c,d=1:f"{m[:,c].min():.{d}f}..{m[:,c].max():.{d}f}"
    ok="STABLE  " if np.ptp(m[:,0])<15 and m[:,0].min()>250 else "not good"
    print(f"{ok} {tag:46s} V {f(0)}  iL {f(1)}  f {f(2,3)}  P {f(3,0)}  Q {f(4,0)}  m {f(5,2)}  peak iL {H[:,1].max():.0f}",flush=True)
if __name__=="__main__":
    for ser in(True,False):
        for Tf in(1e-4,5e-5,2.5e-5):
            for t_out in(3e-5,1e-4):
                for ph in((0,5e-5) if Tf==1e-4 else (0,)):
                    H,g=run(ser,Tf,t_out,phase=ph,tend=.25,start="run",drift=0); say(f"{'series' if ser else 'parallel'} FPGA {Tf*1e6:.0f}us OPAL out {t_out*1e6:.0f}us phase {ph*1e6:.0f}",H,g)
