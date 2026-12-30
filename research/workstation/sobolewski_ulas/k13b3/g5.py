exec(open('../note3/supplement/check_shift10_b3.py').read().split('UMAX=27')[0])
F['W2']=lambda i,j:w(i+j+3); F['H5']=lambda i,j:s(i+j+5)
for u in [1,2,5,6,7,8,17,18,19,20]:
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    D2u,S2u=DS('W2',u); G2=bord('W2',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    T=[DS('H5',3*u+r)[1] for r in range(4)]; g=[bord('H5',3*u+r) for r in range(3)]
    gh_=Q(G1,D1u); nu_=Q(G1,D1v); g2=Q(G2,D2u)
    a=Q(g[0],T[0])-Q(gh,Tu); b2=Q(g[2],T[3])-Q(gh,Tv); b1=Q(g[1],T[1]) if T[1] else None
    print(u, a, a/gh_ if gh_ else None, b2, b2/nu_ if nu_ else None, 'g2',g2, 'mid',b1)
