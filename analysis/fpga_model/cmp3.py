"""FPGA fixed-point steps against the equations read out of the 100 us VI (one loop from the same inputs and the same memory)."""
import re,io,contextlib,random,math,sys
import os; VR=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','vi_reader'); src=open(os.path.join(VR,'check_100us_vi.py')).read().split('# design values\n')[0].replace('__file__','VR+"/x"')
exec(src)
from gfm_lv import GFM
random.seed(3); g=GFM(); worst={}; N=400
FB=dict(FB3399="P",FB3444="Q",FB5243="vd",FB5484="vq",FB12143="id",FB12158="iq")
scale=dict(va=339,vb=339,vc=339,vd=339,vq=339,iLd=20,iLq=20,iOd=20,iOq=20,P_f=1e4,Q_f=1e4,W=314,Vd_ref=339,theta=6.28,iLd_ref=20,iLq_ref=20,iLd_lim=20,iLq_lim=20,vd_star=400,vq_star=400,v_alpha_inv=400,v_beta_inv=400)
skip=0
for n in range(N):
    ang=random.uniform(0,6.28);A=random.uniform(.2,1.1);k=2*math.pi/3;f2=random.uniform(-1,1)
    p=lambda M,s:[M*math.sin(ang+s-x) for x in(0,k,-k)]
    va=p(338.8*A,0);iL=p(18*A,f2);iO=p(17*A,f2*.7); ll=(va[0]-va[1],va[1]-va[2],va[2]-va[0])
    volts=[x/586.9+2 for x in ll]+[x/19.674+2 for x in iL+iO]
    raw=[round(v/(20 if i in(4,5) else 5)*4096) for i,v in enumerate(volts)]
    ai=dict(zip(AI,[r*(20 if i in(4,5) else 5)/4096 for i,r in enumerate(raw)]))
    th=random.uniform(-1,1); st=dict(P=1e4*random.random(),Q=3e3*random.random(),vd=random.uniform(-20,20),vq=random.uniform(-20,20),id=random.uniform(-90,90),iq=random.uniform(-90,90))
    mem={k:st[v] for k,v in FB.items()}; mem['FB4121']=th*math.pi%(2*math.pi)
    o,nf=lv(ai,mem); g.reset(th,**st); g.step(raw)
    if abs(g.o["iLq_lim"])>23.6: skip+=1; continue
    for x in scale:
        e=abs(o[x]-g.o[x])
        if x=='theta': e=min(e,2*math.pi-e)
        worst[x]=max(worst.get(x,0),e/scale[x])
    worst['m']=max(worst.get('m',0),max(abs(a-b) for a,b in zip(o['m'],g.o['m'])))
    lvao=[max(0,min(5,2.5*q+2.5))/5*4096 for q in o['m']]; worst['AO counts']=max(worst.get('AO counts',0),max(abs(a-b) for a,b in zip(lvao,g.o['ao'])))
print("left out, q at its limit:",skip); print(N,"random points; largest difference, % of rated:"); print({k:round(100*v,4) if k!='AO counts' else round(v,2) for k,v in worst.items()}); print("overflow/saturation",g.c.over)
