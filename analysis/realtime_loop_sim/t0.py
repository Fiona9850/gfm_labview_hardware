import numpy as np, s
from s import *
sets={"design 100us":(1e-4,12.566,.078957,.08589,.0046293),"design gains @300":(3e-4,12.566,.236871,.08589,.013888),"Kp_c/3 @300":(3e-4,4.189,.078957,.08589,.013888),"both/3 @300":(3e-4,4.189,.078957,.02863,.0046293)}
h=1e-5
def sim(T,Kc,Kic,Kv,Kiv,pi,d=1.0,load=1.0,miss=0.,tend=1.0,th0=0.,sat=True,seed=0,series=False):
    """independent alpha-beta time stepping with droop, limits, saturation; start from sinusoidal steady state fed by u0, controller takes over at t=0"""
    rng=np.random.default_rng(seed); A,B=plant(h,0,load)
    G=load/R; Y=G+load/(1j*w*Ll)+1j*w*Cf; v0=335.; i0=Y*v0; x=np.array([i0,v0,load*v0/(1j*w*Ll)],complex)
    u0=v0+(Rf+1j*w*Lf)*i0
    N=int(round(T/h)); nd=int(round(d*N)); th=th0; Iv=Ic=0j;Pf=1.5*v0*v0*G;Qf=1.5*v0*v0*load/(w*Ll); a=2*np.pi*30*T
    q=[];u=u0;k=0;Vh=[];mh=[];Ih=[];nxt=0;held=False
    for n in range(int(tend/h)):
        if n==nxt:
            r=np.exp(-1j*th); v,i=x[1]*r,x[0]*r; iO=(G*x[1]+x[2])*r
            S=1.5*v*np.conj(iO); Pf+=a*(S.real-Pf);Qf+=a*(S.imag-Qf)
            wd=314.159-3.14159*(Pf/1e4-.8); Vr=338.85-33.88*(Qf/1e4-.6)
            ev=Vr-v
            if pi: Iv+=Kiv*ev; Iv=complex(np.clip(Iv.real,-16.69,16.69),np.clip(Iv.imag,-16.69,16.69))
            ref=Kv*ev+Iv+iO+1j*wC*v
            iq=np.clip(ref.imag,-16.69,16.69);L=np.sqrt(max(16.69**2-iq*iq,0)); ref=complex(np.clip(ref.real,-L,L),iq) if sat else ref
            ec=ref-i
            if pi: Ic+=Kic*ec; Ic=complex(np.clip(Ic.real,-350,350),np.clip(Ic.imag,-350,350))
            uc=(Kc*ec+Ic+v+1j*wL*i)/r
            if sat:
                abc=np.clip([(uc*np.exp(-2j*np.pi*m/3)).real for m in range(3)],-350,350); uc=2/3*sum(abc[m]*np.exp(2j*np.pi*m/3) for m in range(3))
            q.append((n+nd,uc)); th+=wd*T
            nxt=n+N*(2 if rng.random()<miss else 1)
        while q and q[0][0]<=n: u=q.pop(0)[1]
        if n*h>=0 and not(n==0): pass
        x=A@x+B*(u if n*h>1e-12 else u0*1)
        if not q or True:
            pass
        Vh.append(abs(x[1]));Ih.append(abs(x[0]));mh.append(abs(u)/350)
        if not np.isfinite(Vh[-1]) or Vh[-1]>1e6: return "diverged %.3fs"%(n*h)
    V_=np.array(Vh);m=len(V_)*4//5
    return "V end %.0f..%.0f peak %.0f | iL end %.1f..%.1f | m end %.2f..%.2f"%(V_[m:].min(),V_[m:].max(),V_.max(),min(Ih[m:]),max(Ih[m:]),min(mh[m:]),max(mh[m:]))
