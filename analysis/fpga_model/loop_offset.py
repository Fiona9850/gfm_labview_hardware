"""Closed loop with free OPAL step TO, OPAL output delay t_out (may exceed TO), exact fixed-point FPGA controller."""
import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, math
from gfm_lv import GFM
from gfm_fpga import Lf,Rf,w0,wpw,kiv,kic
from loop_lv import abc,cnt,plant_z,V,Cs,PL,QL,a
from collections import deque
def expm(M):
    n=12;A=M/2**n;E=np.eye(len(M),dtype=complex);X=E.copy()
    for k in range(1,14):X=X@A/k;E=E+X
    for _ in range(n):E=E@E
    return E
def run(TO=1e-4,Tf=3e-5,tc=2.74e-5,t_out=3e-5,ph=0.,tend=.12,pi_at=9.,load=1.,drift=1e-5,kw={},ser=True,moff=(0,0,0),voff=(0,0,0),t_on=0.1):
    if ser: Z=1.5*V*V/(PL-1j*QL)/load; G,R,L=0,Z.real,Z.imag/w0
    else: G,R,L=PL*load/(1.5*V*V),0,1.5*V*V/(QL*load)/w0
    M=np.zeros((4,4),complex); M[:3,:3]=[[-Rf/Lf,-1/Lf,0],[1/Cs,-G/Cs,-1/Cs],[0,1/L,-R/L]]; M[0,3]=1/Lf; E=expm(M*TO); A,B=E[:3,:3],E[:3,3]
    g=GFM(pi=False,**dict(dict(kf=wpw*Tf,kth=Tf/math.pi,kiv=kiv*Tf,kic=kic*Tf),**kw)); g.reset(0.)
    v=V*(-1j); iO=v*plant_z(ser)**-1; x=np.array([iO+1j*w0*Cs*v,v,iO-G*v]) ; 
    aov=[2.5]*3; pend=deque(); outs=deque([(-1.,(x[0],x[1],iO))]); cur=outs[0][1]; tf=ph; n=0; H=[]
    while n*TO<tend:
        t0=n*TO
        while pend and pend[0][0]<=t0: aov=pend.popleft()[1]
        u=sum(max(-1,min(1,(q-2.5)*.4))*a**k for k,q in enumerate([aov[j]+(moff[j]*2.5 if t0>t_on else 0) for j in range(3)]))*2/3*400
        outs.append((t0+t_out,(x[0],x[1],G*x[1]+x[2])))
        while tf<t0+TO:
            while outs and outs[0][0]<=tf: cur=outs.popleft()[1]
            iL,vc,io_=cur; va=abc(vc); ll=[va[0]-va[1],va[1]-va[2],va[2]-va[0]]; il=abc(iL); io=abc(io_)
            raw=[cnt((q+(voff[j] if tf>t_on else 0))/586.9+2,5) for j,q in enumerate(ll)]+[cnt(il[0]/19.674+2,5),cnt(il[1]/19.674+2,20),cnt(il[2]/19.674+2,20)]+[cnt(q/19.674+2,5) for q in io]
            if tf>=pi_at: g.pi=True
            ao=g.step(raw); pend.append((tf+tc,[q/4096*5 for q in ao])); o=g.o; H.append((tf,ll[0],il[0],io[0],o["vd"],o["vq"],o["P_f"],o["Q_f"],max(map(abs,o["m"])),o["W"]/2/math.pi)); tf+=Tf*(1+drift)
        x=A@x+B*u; n+=1
        if abs(x[1])>5e3: break
    return np.array(H),g
def st(H):
    m=H[int(len(H)*.6):]; ok=np.ptp(m[:,4])<20 and np.ptp(m[:,5])<20 and len(H)>100
    return f"{'STABLE' if ok else 'unst  '} vab {abs(m[:,1]).max():.0f} iL {abs(m[:,2]).max():.1f} iO {abs(m[:,3]).max():.1f} vd {m[:,4].min():.0f}..{m[:,4].max():.0f} vq {m[:,5].min():.0f}..{m[:,5].max():.0f} P {m[:,6].mean():.0f} Q {m[:,7].mean():.0f} |m| {m[:,8].max():.2f} f {m[:,9].mean():.3f}"
