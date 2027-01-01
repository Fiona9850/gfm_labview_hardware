"""The FPGA controller exactly as it is built in LabVIEW (GFM_FPGA.vi): one main type S = <+-,25,12> for volts, amps and rad/s."""
import math
from fx import T,Fx,Core
from gfm_fpga import Ts,w0,VLL,IR,Vdc,Lf,Cf,kpc,kic,kpv,kiv,wpw,nP,mQ,V0,S as Srated
S=T(25,12);D=T(25,5);U=T(32,5);PW=T(25,18);TH=T(32,1);IV=T(32,10);SC=T(18,2);G=T(18,1);C=lambda i:T(18,i)
K=dict(offA=(1638.4,C(12)),offC=(409.6,C(12)),gV=(VLL*math.sqrt(2)*5/4096,G),gI=(IR*math.sqrt(2)*5/4096,G),gIC=(IR*math.sqrt(2)*20/4096,G),
 third=(1/3,C(0)),half=(.5,C(1)),k23=(2/3,C(1)),k13=(1/math.sqrt(3),C(1)),kP=(1.5/Srated,C(-11)),kf=(wpw*Ts,C(-4)),Pref=(0.,D),Qref=(0.,D),nP=(nP,C(2)),w0=(w0,S),kth=(Ts/math.pi,C(-13)),
 mQ=(mQ,C(6)),V0=(V0,S),kpv=(kpv,C(-2)),kiv=(kiv*Ts,C(-6)),wC=(w0*3*Cf,C(-7)),Lv=(23.61,IV),lim=(23.61,S),lim2=(557.44,S),kpc=(kpc,C(5)),kic=(kic*Ts,C(-2)),wL=(w0*Lf,C(2)),Lc=(Vdc/2,IV),
 k32=(math.sqrt(3)/2,C(1)),im=(2/Vdc,C(-7)),two11=(2048.,C(13)))
class GFM:
    def __init__(s,pi=True,**kw):
        s.c=Core(); s.pi=pi; s.k={n:s.c.const(kw.get(n,v),t) for n,(v,t) in K.items()}; s.reset()
    def reset(s,th=0.,**st):
        z=lambda t,x=0.:Fx(round(x*2**t.F),t)
        s.th=z(TH,th);s.Pf=z(U,st.get("P",0)/Srated);s.Qf=z(U,st.get("Q",0)/Srated);s.Ivd,s.Ivq,s.Icd,s.Icq=[z(IV,st.get(n,0)) for n in("vd","vq","id","iq")]; s.sn,s.cs=s.c.sincos(s.th,SC)
    def step(s,raw):
        c,k=s.c,s.k; M=lambda a,b,n="M",t=S:c.mul(a,b,t,n,True); A=lambda a,b,n="A",t=S:c.add(a,b,t,n,True); B=lambda a,b,n="B",t=S:c.sub(a,b,t,n,True)
        sg=[(k["offA"],k["gV"])]*3+[(k["offA"],k["gI"])]+[(k["offC"],k["gIC"])]*2+[(k["offA"],k["gI"])]*3
        x=[M(c.sub(Fx(int(r),T(17,17)),o,T(25,13)),g,"in") for r,(o,g) in zip(raw,sg)]
        v=[M(B(x[a],x[b]),k["third"]) for a,b in((0,2),(1,0),(2,1))]
        clarke=lambda a,b,g:(M(B(a,M(A(b,g),k["half"])),k["k23"]),M(B(b,g),k["k13"]))
        park=lambda a,b,sn,cs:(B(M(a,sn),M(b,cs)),A(M(a,cs),M(b,sn)))
        va,vb=clarke(*v);la,lb=clarke(*x[3:6]);oa,ob=clarke(*x[6:9])
        vd,vq=park(va,vb,s.sn,s.cs);ld,lq=park(la,lb,s.sn,s.cs);od,oq=park(oa,ob,s.sn,s.cs)
        P=M(A(M(va,oa,"PW",PW),M(vb,ob,"PW",PW),"PW",PW),k["kP"],"Pu",U);Q=M(B(M(vb,oa,"PW",PW),M(va,ob,"PW",PW),"PW",PW),k["kP"],"Pu",U)
        lpf=lambda u,y:A(y,M(B(u,y,"dP",D),k["kf"],"dP",U),"Pf",U)
        s.Pf=Pf=lpf(P,s.Pf);s.Qf=Qf=lpf(Q,s.Qf)
        w=B(k["w0"],M(B(Pf,k["Pref"],"D",D),k["nP"]));th=c.add(s.th,c.mul(w,k["kth"],TH,"dth"),TH)
        Vr=B(k["V0"],M(B(Qf,k["Qref"],"D",D),k["mQ"]))
        def pi(e,I,kp,ki,L):
            n=c.clip(A(I,M(e,ki,"dI",IV),"I",IV),c.neg(L),L) if s.pi else I
            return A(M(e,kp),I),n
        o1,s.Ivd=pi(B(Vr,vd),s.Ivd,k["kpv"],k["kiv"],k["Lv"]);o2,s.Ivq=pi(c.neg(vq),s.Ivq,k["kpv"],k["kiv"],k["Lv"])
        rd=B(A(o1,od),M(vq,k["wC"]));rq=A(A(o2,oq),M(vd,k["wC"]))
        ql=c.clip(rq,c.neg(k["lim"]),k["lim"]);L=c.cv(c.sqrt(B(k["lim2"],M(ql,ql)),T(25,12)),S);dl=c.clip(rd,c.neg(L),L)
        o3,s.Icd=pi(B(dl,ld),s.Icd,k["kpc"],k["kic"],k["Lc"]);o4,s.Icq=pi(B(ql,lq),s.Icq,k["kpc"],k["kic"],k["Lc"])
        ds=B(A(o3,vd),M(lq,k["wL"]),"vs");qs=A(A(o4,vq),M(ld,k["wL"]),"vs")
        s.th=th;s.sn,s.cs=c.sincos(th,SC); be,al=park(qs,ds,s.sn,s.cs)
        b3=M(be,k["k32"]);h=M(al,k["half"]);abc=[al,B(b3,h),c.neg(A(b3,h))]
        m=[M(u,k["im"],"m") for u in abc];ao=[max(0,min(4095,(M(q,k["two11"],"m2").r>>S.F)+2048)) for q in m]
        o=dict(va=v[0],vb=v[1],vc=v[2],vd=vd,vq=vq,iLd=ld,iLq=lq,iOd=od,iOq=oq,W=w,Vd_ref=Vr,iLd_ref=rd,iLq_ref=rq,iLd_lim=dl,iLq_lim=ql,vd_star=ds,vq_star=qs,v_alpha_inv=al,v_beta_inv=be)
        o={n:float(q) for n,q in o.items()};o.update(P_f=float(Pf)*Srated,Q_f=float(Qf)*Srated,theta=float(th)*math.pi%(2*math.pi),m=[float(q) for q in m],ao=ao);s.o=o
        return ao
