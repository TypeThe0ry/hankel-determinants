exec(open('../note3/supplement/check_shift10_b3.py').read().split('UMAX=27')[0])
F['W2']=lambda i,j:w(i+j+3); F['H5']=lambda i,j:s(i+j+5)
for u in range(0,22):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1)
    D2u,S2u=DS('W2',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1)
    Phih=D1u*Tv+c*D1v*Tu
    h=[DS('H5',3*u+r)[0] for r in range(3)]; T=[DS('H5',3*u+r)[1] for r in range(3)]
    out=[]
    ref=[D2u*D1u*Tu, D2u*Phih, D2u*D1v*Tv]
    for r in range(3):
        out.append(('0' if T[r]==0 else ('ref0' if ref[r]==0 else str(Q(T[r],ref[r])))))
    th=[]
    if T[0]: th.append(Q(h[0],T[0])-(Q(hu,Tu)+1+(Q(S2u,D2u)-Q(S1u,D1u))/2))
    if T[1]:
        P,Ph=P2(u,2+Q(S2u,2*D2u),mu=1); th.append(Q(h[1],T[1])-Q(P,Ph))
    if T[2]: th.append(Q(h[2],T[2])-(Q(hv,Tv)+1+(Q(S2u,D2u)-Q(S1v,D1v))/2))
    print(u,inD(u),out,th)
