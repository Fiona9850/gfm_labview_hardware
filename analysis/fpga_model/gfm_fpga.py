"""Steps 1 to 11 of the GFM controller in fixed point, block by block as they go into LabVIEW FPGA. Ts = 100 us."""
import math
from fx import T,Fx,Core
# ---- values, from the init file of 30 Dec
Ts=1e-4; w0=2*math.pi*50; VLL=415.; S=10e3; IR=S/(math.sqrt(3)*VLL); Vdc=800.; Lf=4e-3; Rf=w0*Lf/5; Cf=2.2e-6
tau=1/(2*math.pi*500); kpc=Lf/tau; kic=Rf/tau
PM=math.pi/4; tz=(1-math.sin(PM))/(1+math.sin(PM)); z=tz/tau; kpv=10*3*math.sqrt(z/tau)*Cf; kiv=kpv*z
wpw=2*math.pi*30; nP=2*math.pi*.2; mQ=.05*VLL*math.sqrt(2/3); V0=VLL*math.sqrt(2/3)
Pref=0.; Qref=0.; Ilim=23.61; Ilim2=557.44
# ---- number types
AI=T(13,13); V=T(25,12); I=T(25,10); IO=T(18,8); SC=T(18,2); P=T(32,18); PD=T(25,18); PU=T(25,5); W=T(25,10); TH=T(32,1)
IVI=T(32,6); IL=T(18,6); IVC=T(32,10); VS=T(25,13); M=T(18,5); C=lambda i:T(18,i)
# name: (value, type, where it comes from)
K=dict(
 offA=(2/(5/4096),C(12),"2 V offset in counts, MXP A and B: 2/(5/4096)"),
 offC=(2/(20/4096),C(10),"2 V offset in counts, MSP C: 2/(20/4096)"),
 gV=(VLL*math.sqrt(2)*5/4096,C(1),"VLL*sqrt(2) = 586.90 V per volt, x 5/4096"),
 gI=(IR*math.sqrt(2)*5/4096,C(-4),"IRated*sqrt(2) = 19.675 A per volt, x 5/4096"),
 gIC=(IR*math.sqrt(2)*20/4096,C(-2),"IRated*sqrt(2) = 19.675 A per volt, x 20/4096 (MSP C)"),
 third=(1/3,C(0),"1/3"), k23=(2/3,C(1),"2/3"), k13=(1/math.sqrt(3),C(1),"1/sqrt(3)"),
 kf=(wpw*Ts,C(-4),"wpw*Ts = 2*pi*30*0.0001"),
 iS=(1/S,C(-12),"1/SRated"), Pref=(Pref,PU,"Pref"), Qref=(Qref,PU,"Qref"),
 nP=(nP,C(2),"nP = 2*pi*0.2"), w0=(w0,W,"w0 = 2*pi*50"), kth=(Ts/math.pi,C(-13),"Ts/pi (theta is kept as theta/pi)"),
 mQ=(mQ,C(6),"mQ = 5 % of 338.85"), V0=(V0,V,"VLL*sqrt(2/3)"),
 kpv=(kpv,C(-2),"kp_v_GFM"), kiv=(kiv*Ts,C(-6),"ki_v_GFM*Ts"), wC=(w0*3*Cf,C(-7),"w0*3*Cf"),
 Iint=(Ilim,IVI,"limit, 1.2*IRated*sqrt(2)"), Ilim=(Ilim,I,"limit, 1.2*IRated*sqrt(2)"), Ilim2=(Ilim2,T(25,11),"23.61 squared, a bit above"),
 kpc=(kpc,C(5),"kp_c_GFM"), kic=(kic*Ts,C(-2),"ki_c_GFM*Ts"), wL=(w0*Lf,C(2),"w0*Lf"), Vint=(Vdc/2,IVC,"Vdc/2"),
 k32=(math.sqrt(3)/2,C(1),"sqrt(3)/2"), im=(2/Vdc,C(-7),"2/Vdc"))
class GFM:
    def __init__(s,trace=False,pi=True,**kw):
        s.c=c=Core(trace); s.pi=pi; s.k={n:c.const(kw.get(n,v),t) for n,(v,t,_) in K.items()}; s.reset()
    def reset(s,th=0.,**st):
        z=lambda t,n,x=0.:Fx(round(x*2**t.F),t,n)
        s.th=z(TH,"s_th",th); s.Pf=z(P,"s_P",st.get("P",0)); s.Qf=z(P,"s_Q",st.get("Q",0))
        s.Ivd,s.Ivq=z(IVI,"s_vd",st.get("vd",0)),z(IVI,"s_vq",st.get("vq",0)); s.Icd,s.Icq=z(IVC,"s_id",st.get("id",0)),z(IVC,"s_iq",st.get("iq",0))
        s.sn,s.cs=s.c.sincos(s.th,SC); s.sn.n,s.cs.n="s_sn","s_cs"
    def step(s,raw):
        """raw: counts of vab vbc vca iLa iLb iLc iOa iOb iOc. iLb and iLc are on MSP C (20 V range), the rest on MXP (5 V range)."""
        c,k=s.c,s.k; o=s.o={}
        x=[Fx(int(r),AI,f"ai{i}") for i,r in enumerate(raw)]
        # 1 scaling
        def sc(i,off,g,t,n): return c.mul(c.sub(x[i],off,T(18,13)),g,t,n,sat=True)
        vab,vbc,vca=[sc(i,k["offA"],k["gV"],V,"vLL") for i in(0,1,2)]
        iL=[sc(3,k["offA"],k["gI"],I,"iL"),sc(4,k["offC"],k["gIC"],I,"iL"),sc(5,k["offC"],k["gIC"],I,"iL")]
        iO=[sc(i,k["offA"],k["gI"],I,"iO") for i in(6,7,8)]
        # 2 line-line to phase, Clarke
        ph=lambda a,b:c.mul(c.sub(a,b,V,"dvLL",True),k["third"],V,"vph")
        v=[ph(vab,vca),ph(vbc,vab),ph(vca,vbc)]
        def clarke(a,b,g,t,n): 
            return (c.mul(c.sub(a,c.half(c.add(b,g,a.t,n+"_sum",True)),a.t,n+"_dif",True),k["k23"],t,n+"_ab",True), c.mul(c.sub(b,g,a.t,n+"_dif",True),k["k13"],t,n+"_ab",True))
        va,vb=clarke(*v,V,"v"); la,lb=clarke(*iL,I,"iL"); oa,ob=clarke(*iO,I,"iO")
        # 3 Park, with sin and cos of the last theta
        def park(a,b,t,n): return (c.sub(c.mul(a,s.sn,t,n),c.mul(b,s.cs,t,n),t,n+"_dq",True), c.add(c.mul(a,s.cs,t,n),c.mul(b,s.sn,t,n),t,n+"_dq",True))
        vd,vq=park(va,vb,V,"v"); ld,lq=park(la,lb,I,"iL"); od,oq=park(oa,ob,I,"iO")
        # 4 P, Q and 30 Hz filter
        oa8,ob8=c.cv(oa,IO,"iO18",True),c.cv(ob,IO,"iO18",True)
        def x15(a): return c.add(a,c.half(a),P,"PQ",True)
        Pi=x15(c.add(c.mul(va,oa8,P,"PQ"),c.mul(vb,ob8,P,"PQ"),P,"PQ",True)); Qi=x15(c.sub(c.mul(vb,oa8,P,"PQ"),c.mul(va,ob8,P,"PQ"),P,"PQ",True))
        def lpf(u,y): return c.add(y,c.mul(c.sub(u,y,PD,"PQ",True),k["kf"],P,"dPQ"),P,"PQ",True)
        s.Pf=Pf=lpf(Pi,s.Pf); s.Qf=Qf=lpf(Qi,s.Qf)
        # 5 droop
        pu=lambda y:c.mul(c.cv(y,PD),k["iS"],PU,"PQpu")
        w=c.sub(k["w0"],c.mul(c.sub(pu(Pf),k["Pref"],PU,"PQpu",True),k["nP"],W,"dW"),W,"W")
        Vr=c.sub(k["V0"],c.mul(c.sub(pu(Qf),k["Qref"],PU,"PQpu",True),k["mQ"],V,"dV"),V,"Vd_ref")
        th=c.add(s.th,c.mul(w,k["kth"],TH,"dth"),TH)     # wraps by itself at +-1, that is +-pi
        # 6 voltage PI
        nI=c.neg(k["Iint"])
        def vpi(e,Iv,ff):
            In=c.clip(c.add(Iv,c.mul(e,k["kiv"],IVI,"dIv"),IVI,"Iv",True),nI,k["Iint"]) if s.pi else Iv
            return In,c.add(c.add(c.mul(e,k["kpv"],I,"kpv"),Iv,I,"iref",True),ff,I,"iref",True)
        s_Ivd,a=vpi(c.sub(Vr,vd,V,"ev",True),s.Ivd,od); rd=c.sub(a,c.mul(vq,k["wC"],I,"wCv"),I,"iref",True)
        s_Ivq,a=vpi(c.neg(vq),s.Ivq,oq); rq=c.add(a,c.mul(vd,k["wC"],I,"wCv"),I,"iref",True)
        # 7 current limit, q first
        lim=k["Ilim"]; ql=c.clip(rq,c.neg(lim),lim); q18=c.cv(ql,IL,"iLq18")
        L=c.cv(c.sqrt(c.sub(k["Ilim2"],c.mul(q18,q18,T(25,11),"iq2"),T(25,11),"I2"),T(18,6)),I); dl=c.clip(rd,c.neg(L),L)
        # 8 current PI
        nV=c.neg(k["Vint"])
        def cpi(e,Ic,ff):
            In=c.clip(c.add(Ic,c.mul(e,k["kic"],IVC,"dIc"),IVC,"Ic",True),nV,k["Vint"]) if s.pi else Ic
            return In,c.add(c.add(c.mul(e,k["kpc"],VS,"kpc",True),Ic,VS,"vs",True),ff,VS,"vs",True)
        s_Icd,a=cpi(c.sub(dl,ld,I,"ei",True),s.Icd,vd); ds=c.sub(a,c.mul(lq,k["wL"],VS,"wLi"),VS,"vs",True)
        s_Icq,a=cpi(c.sub(ql,lq,I,"ei",True),s.Icq,vq); qs=c.add(a,c.mul(ld,k["wL"],VS,"wLi"),VS,"vs",True)
        # 9 inverse Park and Clarke with the new theta
        sn,cs=c.sincos(th,SC)
        al=c.add(c.mul(ds,sn,VS,"vs"),c.mul(qs,cs,VS,"vs"),VS,"vs",True); be=c.sub(c.mul(qs,sn,VS,"vs"),c.mul(ds,cs,VS,"vs"),VS,"vs",True)
        b3=c.mul(be,k["k32"],VS,"vs"); ha=c.half(al)
        abc=[al,c.sub(b3,ha,VS,"vs",True),c.neg(c.add(b3,ha,VS,"vs",True))]
        # 10, 11 modulation and counts: 2.5 V = 2048 counts, so AO = 2048*m + 2048
        ao=[];m=[]
        for u in abc:
            mm=c.mul(u,k["im"],M,"m",True); m.append(mm)
            r=(mm.r+(2048<<0)*0>>0); r=(mm.r*2048>>mm.t.F)+2048; ao.append(max(0,min(4095,r)))
            if c.v is not None: c.v.append(f"assign ao{len(ao)-1} = ({mm.n}[17:13]==5'b0||&{mm.n}[17:13])?{{~{mm.n}[17],{mm.n}[12:2]}}:{{12{{~{mm.n}[17]}}}};")
        o.update(va=v[0],vb=v[1],vc=v[2],vd=vd,vq=vq,iLd=ld,iLq=lq,iOd=od,iOq=oq,P_f=Pf,Q_f=Qf,W=w,Vd_ref=Vr,iLd_ref=rd,iLq_ref=rq,iLd_lim=dl,iLq_lim=ql,vd_star=ds,vq_star=qs,v_alpha_inv=al,v_beta_inv=be)
        o={n:float(q) for n,q in o.items()}; o["theta"]=float(th)*math.pi%(2*math.pi); o["m"]=[float(q) for q in m]; o["ao"]=ao; s.o=o
        s.next=dict(s_th=th,s_P=Pf,s_Q=Qf,s_vd=s_Ivd,s_vq=s_Ivq,s_id=s_Icd,s_iq=s_Icq)
        if c.v is None: s.th,s.Ivd,s.Ivq,s.Icd,s.Icq,s.sn,s.cs=th,s_Ivd,s_Ivq,s_Icd,s_Icq,sn,cs
        return ao
