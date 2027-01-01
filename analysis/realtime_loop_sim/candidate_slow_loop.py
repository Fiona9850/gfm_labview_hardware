import os,sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
sys.argv=['g','T']
import io,contextlib,numpy as np
with contextlib.redirect_stdout(io.StringIO()): from g import worst
ds=(.33,.67,1,1.33,1.67)
for T in(3e-4,3.15e-4,3.3e-4,3.6e-4,4e-4):
  s=T/3e-4
  for n,k in(("unchanged Ki*Ts",(2,.36,0,.013888)),("rescaled",(2,.36*s,0,.013888*s))):
    print(round(T*1e6),n,"series",[round(worst(T,[d],k,0,0,series=(1,)),1) for d in ds],"parallel",[round(worst(T,[d],k,0,0,series=(0,)),1) for d in ds])
  print(round(T*1e6),"PI off",[round(worst(T,(.67,1,1.33,1.67),(2,0,0,0),0,0,0,series=(q,)),1) for q in(1,0)],"design gains",[round(worst(T,(1,),(12.566,789.57*T,.08589,46.29*T),series=(q,)),1) for q in(1,0)])
