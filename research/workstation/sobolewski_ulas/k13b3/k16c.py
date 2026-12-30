exec(open('k16a.py').read().split('bad=0')[0])
for u in [1,2,5,6,7,8,17,18,19,20]:
    D2,S2=DS('W2',u); D2v,S2v=DS('W2',u+1); G2=bord('W2',u)
    h2,T2=DS('H6',3*u+2); T1=DS('H6',3*u+1)[1]; T3=DS('H6',3*u+3)[1]
    g6=[bord('H6',3*u+r) for r in range(3)]
    kap=Q(h2,T1)/(Q(G2,D2)**2) if T1 and G2 else None
    kap2=Q(h2,T3)/(Q(G2,D2v)**2) if T3 and G2 else None
    a=Q(g6[1],h2)*Q(G2,D2) if h2 else None
    bb=Q(g6[2],T3)/Q(G2,c*D2v) if T3 and G2 else None
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    cc=Q(g6[0],T1)/Q(gh,Tv) if T1 and gh else None
    print(u,'kap',kap,'kap2',kap2,'g6_1*g2/h',a,"g6_2 ratio",bb,'g6_0 ratio',cc, 'T1/T0', Q(T1,DS('H6',3*u)[1])/Q(Tv,Tu) if DS('H6',3*u)[1] and Tu else None)
