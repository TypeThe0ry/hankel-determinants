exec(open('k10.py').read().split("bad=0")[0])
F['H2']=lambda i,j:s(i+j+2)
def P2(q,x,mu):
    d,S=DS('W1',q); e,eS=DS('W1',q+1); G=bord('W1',q)
    hA,TA=DS('H2',q+1); hB,TB=DS('H2',q); gm=bord('H2',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-q_(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-q_(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
for p in range(0,30):
    if not(inD(p) or inD(p+1)): continue
    u=3*p+2
    P,Phi=P2(u,0,2)
    h,T=DS('H1',p+1); D,S=DS('W',p+1)
    print(p, q_(P,Phi)-q_(h,T), q_(S,D), q_(P,Phi)-q_(h,T)+q_(3,2)*q_(S,D))
