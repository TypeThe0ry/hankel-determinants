import os,sys,json; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t in range(0,60): F['W%d'%t]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t)
for m in range(1,60): F['H%d'%m]=(lambda mm:(lambda i,j:s(i+j+mm)))(m)
# sigma of W^(m) at hat q, a=0 and a=1
for m,q in [(2,2),(5,5),(2,5),(8,8),(6,6),(15,15),(6,15),(18,18)]:
    d,S=DS('W%d'%m,q); print('sigmaW(m)',m,q,Q(S,d) if d else None)
bad=0;n=0
for m1 in (2,5,8):
  j=(m1-2)//3; m=3*m1
  for u in range(0,8):
    q1=3*u+2; q=3*q1
    Wn='W%d'%(m-1); Hn='H%d'%m
    d,S=DS(Wn,q); e,eS=DS(Wn,q+1); G=bord(Wn,q); hA,TA=DS(Hn,q+1); hB,TB=DS(Hn,q); gm=bord(Hn,q)
    Phi=d*TA+c*e*TB
    hJ,TJ=DS('H%d'%(j+1),u+1); dJ,SJ=DS('W%d'%j,u+1)
    if not (Phi and TJ and dJ): continue
    n+=1
    for mu,x in ((2,1),(1,2)):
        P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
        pred=x+2*mu+Q(mu,4)-Q(3*mu*mu,8)-Q(7,8)+Q(hJ,TJ)-Q(3,2)*Q(SJ,dJ)
        print(m,q,mu,Q(P,Phi),pred,Q(G*gm,Phi))
        if Q(P,Phi)!=pred: bad+=1
print('n',n,'bad',bad)
