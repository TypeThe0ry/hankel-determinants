exec(open('k10.py').read().split("bad=0")[0])
F['H2']=lambda i,j:s(i+j+2)
for u in range(0,30):
    q=3*u+2
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    if not(D1u and D1v and G1): continue
    hA,TA=DS('H4',q+1); hB,TB=DS('H4',q)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1)
    rho=q_(D1u,D1v)
    print(u,'tau',q_(TB,TA),'(rho+2Tu/Tv)',rho+2*q_(Tu,Tv),'ratio',q_(TB,TA)/(rho+2*q_(Tu,Tv)) if rho+2*q_(Tu,Tv) else None)
