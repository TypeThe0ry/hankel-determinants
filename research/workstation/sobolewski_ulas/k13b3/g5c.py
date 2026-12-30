exec(open('../note3/supplement/check_shift10_b3.py').read().split('UMAX=27')[0])
F['W2']=lambda i,j:w(i+j+3); F['H5']=lambda i,j:s(i+j+5)
import numpy as np
rows={'T1':[],'T2':[]}
for u in range(1,30):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    D2u,S2u=DS('W2',u); G2=bord('W2',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    if not(D1u and D1v and D2u and Tu and Tv): continue
    T=[DS('H5',3*u+r)[1] for r in range(4)]; g1=bord('H5',3*u+1)
    feats=[Q(gh,Tu),Q(gh,Tv),Q(G1,D1u),Q(G1,D1v),Q(G2,D2u),Q(1)]
    for k,den in [('T1',T[1]),('T2',T[2])]:
        if den: rows[k].append((u,Q(g1,den),feats))
for k,R in rows.items():
    A=np.array([[float(f) for f in r[2]] for r in R]); y=np.array([float(r[1]) for r in R])
    sol,res,rk,sv=np.linalg.lstsq(A,y,rcond=None); print(k,len(R),rk,np.round(sol,4),'maxres',np.abs(A@sol-y).max())
