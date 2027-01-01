from gfm_fpga import *
g=GFM(trace=True); g.step([1638]*9)
v=g.c.v; st=g.next; ty=dict(s_th=TH,s_P=P,s_Q=P,s_vd=IVI,s_vq=IVI,s_id=IVC,s_iq=IVC)
# find sqrt input: the wire made just before first use of sq is the I2 output; expose sqrt and sincos as separate modules
i=next(j for j,l in enumerate(v) if 'sq' in l.split('=',1)[1]); sqin=v[i-1].split()[3]
o=["module gfm(input clk, input en,"+",".join(f"input signed [12:0] ai{i}" for i in range(9))+", output reg [11:0] q0,q1,q2);","wire [11:0] ao0,ao1,ao2;","wire signed [17:0] sn,cs,sq; reg signed [17:0] s_sn,s_cs;"]
o+=[f"reg signed [{t.W-1}:0] {n}=0;" for n,t in ty.items()]
body=[l for l in v]
o+=body[:i]+[f"sqrt24 usq(clk,{sqin}[24:0],sq);"]+body[i:]+[f"cordic uc(clk,{st['s_th'].n},sn,cs);"]
o+=["always @(posedge clk) if(en) begin"]+[f"{n}<={x.n};" for n,x in st.items()]+["s_sn<=sn;s_cs<=cs;q0<=ao0;q1<=ao1;q2<=ao2;end","endmodule"]
# wires used before declaration (sn, cs) are declared at the top
o+=["""module cordic(input clk,input signed [31:0] th,output signed [17:0] s,output signed [17:0] c);
wire signed [21:0] x[0:18],y[0:18]; wire signed [23:0] z[0:18]; wire q=th[31]^th[30];
assign x[0]=q?-22'sd636750:22'sd636750; assign y[0]=0; assign z[0]={q?~th[31]:th[31],th[30:8]};
"""+"\n".join(f"assign x[{i+1}]=z[{i}][23]?x[{i}]+(y[{i}]>>>{i}):x[{i}]-(y[{i}]>>>{i}); assign y[{i+1}]=z[{i}][23]?y[{i}]-(x[{i}]>>>{i}):y[{i}]+(x[{i}]>>>{i}); assign z[{i+1}]=z[{i}][23]?z[{i}]+24'sd{round(math.atan(2**-i)/math.pi*2**23)}:z[{i}]-24'sd{round(math.atan(2**-i)/math.pi*2**23)};" for i in range(18))+"\nassign c=x[18][21:4]; assign s=y[18][21:4]; endmodule"]
o+=["module sqrt24(input clk,input signed [24:0] a,output signed [17:0] r);\nwire [35:0] v={1'b0,a[23:0],11'b0}; wire [17:0] q[0:18]; assign q[0]=0;\n"+"\n".join(f"wire [17:0] t{i}=q[{i}]|18'd{1<<17-i}; assign q[{i+1}]=(t{i}*t{i}<=v)?t{i}:q[{i}];" for i in range(0))+"\nreg [35:0] rem; reg [17:0] rt; reg [5:0] n; always @(posedge clk) begin if(n==18) begin n<=0; rem<=v; rt<=0; end else begin n<=n+1; if(rem>={rt,2'b01}) begin rem<=(rem-{rt,2'b01})<<2; rt<={rt[16:0],1'b1}; end else begin rem<=rem<<2; rt<={rt[16:0],1'b0}; end end end assign r=rt; endmodule"]
open('gfm.v','w').write("\n".join(o))
