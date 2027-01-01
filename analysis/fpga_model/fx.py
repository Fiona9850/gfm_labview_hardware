"""Fixed-point numbers with LabVIEW FPGA rules. Type <+-,W,I>: W bits in total, I integer bits (sign included), step = 2^(I-W).
Every operation can also be written out as Verilog, to count the FPGA parts it needs."""
import math
class T(tuple):
    def __new__(c,W,I): return tuple.__new__(c,(W,I))
    W=property(lambda s:s[0]); I=property(lambda s:s[1]); F=property(lambda s:s[0]-s[1])
    def __str__(s): return f"<±,{s[0]},{s[1]}>"
class Fx:
    __slots__=("r","t","n")
    def __init__(s,r,t,n=None): s.r=r;s.t=t;s.n=n
    def __float__(s): return s.r*2.0**(-s.t.F)
class Core:
    def __init__(s,trace=False): s.v=[] if trace else None; s.k=0; s.over={}; s.nmul=0; s.peak={}; s.wide=[]
    def wire(s,expr,W):
        s.k+=1; n=f"w{s.k}"; s.v.append(f"wire signed [{W-1}:0] {n} = {expr};"); return n
    def out(s,r,F,W0,t,name,sat,n):
        """bring raw r (F fraction bits, W0 bits wide) to type t: truncate, then saturate or wrap"""
        sh=F-t.F; q=r>>sh if sh>=0 else r<<-sh; W1=W0-sh
        lo,hi=-(1<<t.W-1),(1<<t.W-1)-1; bad=not lo<=q<=hi
        if name: 
            a=abs(q)/(1<<t.W-1); s.peak[name]=max(s.peak.get(name,0),a)
        if bad:
            s.over[name]=s.over.get(name,0)+1
            q=(lo if q<lo else hi) if sat else (q-lo)%(1<<t.W)+lo
        if s.v is not None:
            e=f"({n} >>> {sh})" if sh>0 else (f"({{{n},{-sh}'b0}})" if sh<0 else n)
            W1=max(W1,1); m=s.wire(f"$signed({e})",max(W1,t.W)) if True else e
            if sat and W1>t.W: n=s.wire(f"({m}>$signed({W1}'sd{hi}))?{t.W}'sd{hi}:({m}<-$signed({W1}'sd{hi}))?-{t.W}'sd{hi}:{m}[{t.W-1}:0]",t.W)
            else: n=s.wire(f"{m}[{t.W-1}:0]",t.W)
        return Fx(q,t,n)
    def const(s,x,t):
        r=round(x*2**t.F); assert abs(r)<(1<<t.W-1),(x,t)
        return Fx(r,t,s.wire(f"{'-' if r<0 else ''}{t.W}'sd{abs(r)}",t.W) if s.v is not None else None)
    def mul(s,a,b,t,name=None,sat=False):
        s.nmul+=1; w=sorted((a.t.W,b.t.W))
        if w[1]>25 or w[0]>18: s.wide.append((name,a.t,b.t))
        W=a.t.W+b.t.W; n=s.wire(f"{a.n}*{b.n}",W) if s.v is not None else None
        return s.out(a.r*b.r,a.t.F+b.t.F,W,t,name,sat,n)
    def add(s,a,b,t,name=None,sat=False,sub=False):
        F=max(a.t.F,b.t.F); x=a.r<<F-a.t.F; y=b.r<<F-b.t.F; W=max(a.t.I,b.t.I)+F+1; n=None
        if s.v is not None:
            sh=lambda q:f"{{{q.n},{F-q.t.F}'b0}}" if F>q.t.F else q.n
            p=s.wire(f"$signed({sh(a)})",W);q=s.wire(f"$signed({sh(b)})",W); n=s.wire(f"{p}{'-' if sub else '+'}{q}",W)
        return s.out(x-y if sub else x+y,F,W,t,name,sat,n)
    def sub(s,a,b,t,name=None,sat=False): return s.add(a,b,t,name,sat,True)
    def half(s,a):  # x0.5 only moves the point: no hardware
        return Fx(a.r,T(a.t.W,a.t.I-1),a.n)
    def cv(s,a,t,name=None,sat=False): return s.out(a.r,a.t.F,a.t.W,t,name,sat,a.n)
    def neg(s,a): 
        r=min(-a.r,(1<<a.t.W-1)-1); return Fx(r,a.t,s.wire(f"-{a.n}",a.t.W) if s.v is not None else None)
    def clip(s,a,lo,hi):
        r=max(lo.r,min(hi.r,a.r)); assert a.t==lo.t==hi.t
        return Fx(r,a.t,s.wire(f"({a.n}>{hi.n})?{hi.n}:({a.n}<{lo.n})?{lo.n}:{a.n}",a.t.W) if s.v is not None else None)
    def sincos(s,th,t):  # High Throughput Sine & Cosine, input in units of pi
        x=th.r*2.0**(-th.t.F)*math.pi; q=lambda y:math.floor(y*2**t.F+.5)
        return (Fx(q(math.sin(x)),t,"sn"),Fx(q(math.cos(x)),t,"cs"))
    def sqrt(s,a,t):
        assert a.r>=0; sh=2*t.F-a.t.F; r=math.isqrt(a.r<<sh if sh>=0 else a.r>>-sh); return Fx(r,t,"sq")
