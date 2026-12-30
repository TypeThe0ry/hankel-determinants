exec(open('../note3/supplement/check_shift10_b3.py').read().split('UMAX=27')[0])
F['W2']=lambda i,j:w(i+j+3); F['H5']=lambda i,j:s(i+j+5)
import sympy as sp
rows=[]
for u in [1,2,5,6,7,8,17,18,19,20,24,25,26]:
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    D2u,S2u=DS('W2',u); G2=bord('W2',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    T=[DS('H5',3*u+r)[1] for r in range(4)]; g2_=bord('H5',3*u+2)
    for den,name in [(T[2],'T2'),(T[3],'T3')]:
        if den==0: continue
        y=Q(g2_,den)
        feats=[Q(gh,Tu),Q(gh,Tv),Q(G1,D1u),Q(G1,D1v),Q(G2,D2u),Q(1),Q(G1*G2,D1v*D2u),Q(S2u,D2u),Q(S1v,D1v)]
        rows.append((name,u,y,feats))
import numpy as np
for name in ["T2","T3"]:
    R=[r for r in rows if r[0]==name]
    A=np.array([[float(f) for f in r[3]] for r in R]); y=np.array([float(r[2]) for r in R])
    sol,res,rk,sv=np.linalg.lstsq(A,y,rcond=None); print(name,len(R),rk,np.round(sol,4),'maxres',np.abs(A@sol-y).max())
