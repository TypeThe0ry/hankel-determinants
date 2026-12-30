import os; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H3']=lambda i,j:s(i+j+3); F['H7']=lambda i,j:s(i+j+7); F['W6']=lambda i,j:w(i+j+7)
bad=0
for u in range(0,24):
    D2,S2=DS('W2',u); D2v,S2v=DS('W2',u+1); G2=bord('W2',u)
    h3,T3=DS('H3',u); h3v,T3v=DS('H3',u+1); g3=bord('H3',u)
    T=[DS('H7',3*u+r)[1] for r in range(4)]; g=[bord('H7',3*u+r) for r in range(3)]
    if D2*T3*g[0]!=T[0]*(D2*g3+c*G2*T3): bad+=1; print('d0',u)
    if D2v*T3v*g[2]!=T[3]*(D2v*g3-G2*T3v): bad+=1; print('d2',u)
    Phit=D2*T3v+c*D2v*T3
    Z=inD(u) or inD(u+1) or inD(u+2)
    if (Phit!=0)!=Z: bad+=1; print('Phi zs',u)
    if u>=1 and (T[0]!=0)!=(inD(u-1) or inD(u+2)): bad+=1; print('T0 zs',u)
    if not(D2 and D2v and T3 and T3v and G2 and Phit): continue
    t=Q(S2,D2); tp=Q(S2v,D2v); MM=1+3*t; Mp=1+3*tp
    dl=Q(D2v,D2); gt=Q(G2,D2); Dt=tp-t; rt=Q(T3v,T3)/(c*dl); bt=Q(h3,T3)-Q(h3v,T3v); Wt=gt*Q(g3,T3)/dl
    for q,(Dp,rp,Wp,bp) in ((3*u,(1/MM,MM*(rt+1)/Dt,Wt/Dt+c,(bt*rt+2*Dt+2*Wt)/(rt+1))),
                           (3*u+2,(-1/Mp,-Dt*rt/(Mp*(rt+1)),(Wt-c*Dt*rt)/(Mp*(rt+1)),(2*Dt*rt+bt-2*Wt)/(rt+1)))):
        d,S=DS('W6',q); e,eS=DS('W6',q+1); G=bord('W6',q); hA,TA=DS('H7',q+1); hB,TB=DS('H7',q); gm=bord('H7',q)
        l=Q(G,e); DP=Q(eS,e)-Q(S,d)
        got=(DP,l*l*TA/(c*DP*TB),l*gm/TB,Q(hB,TB)-Q(hA,TA))
        if got!=(Dp,rp,Wp,bp): bad+=1; print('A-type',u,q,got,(Dp,rp,Wp,bp))
print('bad',bad)
