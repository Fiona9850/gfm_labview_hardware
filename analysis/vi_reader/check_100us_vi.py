"""Feed 300 random inputs to the equations read out of the 100 us VI and to the design equations; print the largest relative difference."""
import re,math,random
def clip(x,lo,up): return max(lo,min(up,x))
def rem(a,b): return a%b
eq={}
fb={}
import os
for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'100us_vi_equations.txt')):
    l=l.rstrip('\n')
    if l.startswith('FB'):
        n,r=l.split(' <= ');fb[n]=r.split('  init')[0]
    elif ' = ' in l:
        n,r=l.split(' = ',1);eq[n]=r
AI=['vab[A/AI0]','vbc[A/AI1]','vca[A/AI2]','iLa[B/AI2]','iLb[C/AI0]','iLc[C/AI1]','iOa[A/AI3]','iOb[B/AI0]','iOc[B/AI1]']
def lv(ai,st):
    memo={}
    def ev(r):
        if r.startswith('bundle') : return None
        r=re.sub(r'\{([^}]*)\}',lambda m:'(%r)'%val(m.group(1)),r)
        for k,v in ai.items(): r=r.replace(k,'(%r)'%v)
        r=re.sub(r'FB\d+',lambda m:'(%r)'%st[m.group(0)],r)
        return eval(r,{'sin':math.sin,'cos':math.cos,'sqrt':math.sqrt,'clip':clip,'rem':rem})
    def val(n):
        if n not in memo: memo[n]=ev(eq[n])
        return memo[n]
    names=['va','vb','vc','vd','vq','iLd','iLq','iOd','iOq','P_f','Q_f','W','Vd_ref','theta','iLd_ref','iLq_ref','iLd_lim','iLq_lim','vd_star','vq_star','v_alpha_inv','v_beta_inv']
    o={n:val(n) for n in names}; nf={k:ev(v) for k,v in fb.items()}
    a,b=o['v_alpha_inv'],o['v_beta_inv']; o['m']=[x*0.0025 for x in(a,b*0.866025-a*.5,-(b*.866025+a*.5))]
    return o,nf
# design values
w0=2*math.pi*50;VLL=415;S=10e3;Ir=S/(math.sqrt(3)*VLL);Lf=4e-3;Rf=w0*Lf/5;Cf=2.2e-6;Ts=1e-4
tau=1/(2*math.pi*500);kpc=Lf/tau;kic=Rf/tau;PM=math.pi/4;tz=(1-math.sin(PM))/(1+math.sin(PM));z=tz/tau;bw=math.sqrt(z/tau);kpv=30*bw*Cf;kiv=kpv*z
wpw=2*math.pi*30;nP=.4*math.pi;mQ=.05*VLL*math.sqrt(2/3)
def park(a,b,c,t):
    k=2*math.pi/3
    return 2/3*(a*math.sin(t)+b*math.sin(t-k)+c*math.sin(t+k)),2/3*(a*math.cos(t)+b*math.cos(t-k)+c*math.cos(t+k))
def ref(ph,st,Pr=0,Qr=0,same=False,cfk=3):
    vab,vbc,vca,iL,iO=ph
    v=((vab-vca)/3,(vbc-vab)/3,(vca-vbc)/3); t=st['th']
    vd,vq=park(*v,t);ld,lq=park(*iL,t);od,oq=park(*iO,t)
    P=sum(x*y for x,y in zip(v,iO)); Q=((v[1]-v[2])*iO[0]+(v[2]-v[0])*iO[1]+(v[0]-v[1])*iO[2])/math.sqrt(3)
    Q=-Q if False else Q
    Pf=st['P']+(P-st['P'])*wpw*Ts;Qf=st['Q']+(Q-st['Q'])*wpw*Ts
    W=w0-nP/S*(Pf-Pr*S);Vr=VLL*math.sqrt(2/3)-mQ/S*(Qf-Qr*S);th=(t+W*Ts)%(2*math.pi)
    iv=(st['vd']+kiv*Ts*(Vr-vd),st['vq']+kiv*Ts*(-vq))
    rd=kpv*(Vr-vd)+st['vd']+od-w0*cfk*Cf*vq; rq=kpv*(-vq)+st['vq']+oq+w0*cfk*Cf*vd
    return dict(va=v[0],vb=v[1],vc=v[2],vd=vd,vq=vq,iLd=ld,iLq=lq,iOd=od,iOq=oq,P_f=Pf,Q_f=Qf,W=W,Vd_ref=Vr,theta=th,iLd_ref=rd,iLq_ref=rq)
def cur(o,st):
    d=kpc*(o['iLd_lim']-o['iLd'])+st['id']+o['vd']-w0*Lf*o['iLq'];q=kpc*(o['iLq_lim']-o['iLq'])+st['iq']+o['vq']+w0*Lf*o['iLd'];t=o['theta'];k=2*math.pi/3
    return d,q,[2/800*(d*math.sin(t-x)+q*math.cos(t-x)) for x in(0,k,-k)]
random.seed(1);worst={}
for n in range(300):
    ang=random.uniform(0,6.28);A=random.uniform(.2,1);k=2*math.pi/3;f2=random.uniform(-1,1)
    p=lambda M,s:[M*math.sin(ang+s-x) for x in(0,k,-k)]
    va=p(338.8*A,0);iL=p(15*A,f2);iO=p(12*A,f2*.7)
    ll=(va[0]-va[1],va[1]-va[2],va[2]-va[0])
    ai=dict(zip(AI,[x/586.9+2 for x in ll]+[iL[0]/19.674+2,iL[1]/19.674+2,iL[2]/19.674+2]+[x/19.674+2 for x in iO]))
    st=dict(th=random.uniform(0,6.28),P=5e3*random.random(),Q=1e3*random.random(),vd=random.uniform(-3,3),vq=random.uniform(-3,3),id=random.uniform(-9,9),iq=random.uniform(-9,9))
    o,nf=lv(ai,{'FB4121':st['th'],'FB3399':st['P'],'FB3444':st['Q'],'FB5243':st['vd'],'FB5484':st['vq'],'FB12143':st['id'],'FB12158':st['iq']})
    s=ref((*ll,iL,iO),st); d,q,m=cur(o,st); s.update(vd_star=d,vq_star=q)
    scale=dict(va=339,vb=339,vc=339,vd=339,vq=339,iLd=20,iLq=20,iOd=20,iOq=20,P_f=1e4,Q_f=1e4,W=314,Vd_ref=339,theta=6.28,iLd_ref=20,iLq_ref=20,vd_star=350,vq_star=350)
    for x in s: 
        e=abs(s[x]-o[x])/scale[x]
        if x=='theta': e=min(e,1-e)
        worst[x]=max(worst.get(x,0),e)
    worst['m']=max(worst.get('m',0),max(abs(a-b) for a,b in zip(m,o['m'])))
print({k:'%.1e'%v for k,v in worst.items()})
print('kpv',kpv,'kivTs',kiv*Ts,'3w0Cf',3*w0*Cf,'w0Cf',w0*Cf,'kpc',kpc,'kicTs',kic*Ts,'w0Lf',w0*Lf,'ISat',1.2*Ir,(1.2*Ir)**2,'k',wpw*Ts,'mQ',mQ,'V0',VLL*math.sqrt(2/3),'IrPk',Ir*math.sqrt(2),'2/Vdc',2/800)
