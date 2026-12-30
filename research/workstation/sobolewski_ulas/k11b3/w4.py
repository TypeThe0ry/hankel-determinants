exec(open('red11.py').read().split('def up2')[0])
from flint import fmpz
for q in range(0,30):
    D1,S1=DS('W1',q); D1v,S1v=DS('W1',q+1); D2,S2=DS('W2',q); G1=bord('W1',q); G2=bord('W2',q)
    d0,S0=DS('W4',3*q); d1,_=DS('W4',3*q+1); d2,S2b=DS('W4',3*q+2)
    g0,g1,g2=bord('W4',3*q),bord('W4',3*q+1),bord('W4',3*q+2)
    print(q,'D4:',d0,d1,d2,'| D1^2 D2(1+2s1+s2)',D1*D1*(D2+2*S1*D2//max(D1,1) if False else 0), 'G4:',g0,g1,g2,'| G1',G1,'G2',G2,'D1',D1,D1v,'D2',D2, DS('W2',q+1)[0])
