import numpy as np, s, t0 as t
Z=1.5*335**2/(7907-1407j); Rs=Z.real; Ls=Z.imag/s.w
def plant_series(h,frame,load=1.0):
    j=1j*s.w if frame else 0
    M=np.zeros((4,4),complex);M[:3,:3]=[[-s.Rf/s.Lf-j,-1/s.Lf,0],[1/s.Cf,-j,-1/s.Cf],[0,load/Ls,-Rs/Ls-j]];M[0,3]=1/s.Lf
    E=s.expm(M*h);return E[:3,:3],E[:3,3]
