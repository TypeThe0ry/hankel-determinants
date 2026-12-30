exec(open('../note3/supplement/check_shift10_b3.py').read().split('UMAX=27')[0])
F['W2']=lambda i,j:w(i+j+3); F['H5']=lambda i,j:s(i+j+5); F['W4']=lambda i,j:w(i+j+5)
def sg(a,b):
    if a==0 or b==0: return '.'
    return '+' if a/b>0 else '-'
for u in range(1,28):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    D2u,S2u=DS('W2',u); G2=bord('W2',u); D2v,S2v=DS('W2',u+1); G2v=bord('W2',u+1); D1w,_=DS('W1',u+2)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1)
    Ph=D1u*Tv+c*D1v*Tu
    T=[DS('H5',3*u+r)[1] for r in range(4)]
    D4=[DS('W4',3*u+r) for r in range(4)]; G4=[bord('W4',3*u+r) for r in range(3)]
    L=(D1u**2*D2u+2*S1u*D1u*D2u+S2u*D1u**2) # D1^2 D2 L
    Lp=(D1v**2*D2u+2*S1v*D1v*D2u+S2u*D1v**2)
    out=[sg(T[1]*D1u*Tu, T[0]*Ph), sg(T[2]*Ph, T[1]*c*D1v*Tv),
         sg(D4[0][0],L), sg(D4[1][0],G1*G1*D2u), sg(D4[2][0],Lp), sg(G4[0],G1*D1u*D2u), sg(G4[1],D1v*G1*D2u), sg(G4[2],D1v**2*G2),
         sg(D4[3][0], D1v**2*D2v+2*S1v*D1v*D2v+S2v*D1v**2)]
    print(u,(-1)**u,''.join(out))
