import numpy as np
w=2*np.pi*50; Lf,Rf,Cf=4e-3,.2513,6.6e-6; V=335.;R=1.5*V*V/7907;Ll=1.5*V*V/1407/w
def expm(M):
    n=max(0,int(np.ceil(np.log2(max(np.abs(M).sum(1).max(),1e-9))))+4);A=M/2**n;E=np.eye(len(M),dtype=complex);T=E.copy()
    for k in range(1,16):T=T@A/k;E=E+T
    for _ in range(n):E=E@E
    return E
def plant(h,frame,load=1.0):
    s=1j*w if frame else 0
    G=load/R; A=np.array([[-Rf/Lf-s,-1/Lf,0],[1/Cf,-G/Cf-s,-1/Cf],[0,load/Ll,-s]],complex)
    M=np.zeros((4,4),complex);M[:3,:3]=A;M[0,3]=1/Lf;E=expm(M*h);return E[:3,:3],E[:3,3]
wL,wC=w*Lf,w*Cf
def eig(Ts,d,Kc,Kic,Kv,Kiv,pi=1,ffi=1,ffv=1,load=1.0):
    # d=delay seconds (0<d<=2Ts); linear, synchronous frame; x=[iL,vC,iLd,Iv,Ic,u1,u2]
    n=int(d//Ts+1e-9); fr=d-n*Ts
    if fr<1e-12 and n>0: n-=1; fr=Ts
    G=load/R; N=7
    e=np.eye(N,dtype=complex); iL,vC,iLL,Iv,Ic,u1,u2=e
    iO=G*vC+iLL
    ev=-vC; Ivn=Iv+pi*Kiv*ev
    ref=Kv*ev+Ivn+ffi*iO+1j*wC*vC
    ec=ref-iL; Icn=Ic+pi*Kic*ec
    u=Kc*ec+Icn+ffv*vC+1j*wL*iL
    # held in stationary frame: value in rotating frame drops by exp(-jw t): include as constant phase lag at mid-hold
    old,new={0:(u1,u),1:(u2,u1)}[n]
    A1,B1=plant(fr,1,load); A2,B2=plant(Ts-fr,1,load) if Ts-fr>1e-12 else (np.eye(3),np.zeros(3))
    X=np.array([iL,vC,iLL]); X=A1@X+np.outer(B1,old); X=A2@X+np.outer(B2,new)
    M=np.vstack([X,Ivn,Icn,u,u1])
    ev_=np.linalg.eigvals(M)
    if not pi: ev_=ev_[np.abs(ev_-1)>1e-7]
    return np.abs(ev_).max()
if __name__=="__main__":
    sets={"design 100us":(1e-4,12.566,.078957,.08589,.0046293),"design gains @300":(3e-4,12.566,.236871,.08589,.013888),"Kp_c/3 @300":(3e-4,4.189,.078957,.08589,.013888),"both/3 @300":(3e-4,4.189,.078957,.02863,.0046293)}
    print("R",R,"L",Ll,"fres",1/(2*np.pi*np.sqrt(Lf*Cf)))
    for k,(T,*g) in sets.items():
        for pi in(1,0):
            print(k,"PI_ON",pi,[f"d={f:.2f}Ts:{eig(T,f*T,*g,pi=pi):.3f}" for f in(.05,.33,.67,1,1.33,1.67)])
    print("best stable over grid, Ts=300, max|eig|")
    for ffi in(1,0):
      for ffv in(1,0):
        for f in(.67,1,1.33):
          b=min((eig(3e-4,f*3e-4,kc,kc*62.83*3e-4,kv,kv*539*3e-4,ffi=ffi,ffv=ffv),kc,kv) for kc in np.geomspace(.05,20,40) for kv in np.geomspace(1e-4,.1,30))
          print("ffi",ffi,"ffv",ffv,"delay",f,"best",tuple(round(float(x),4) for x in b))
