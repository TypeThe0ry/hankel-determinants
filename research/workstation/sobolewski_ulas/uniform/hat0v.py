import os,sys,json; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t in range(0,40): F['W%d'%t]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t)
for m in range(1,41): F['H%d'%m]=(lambda mm:(lambda i,j:s(i+j+mm)))(m)
bad=0;n=0;deg=[]
for m in range(2,32,3):
  j=(m-2)//3
  for u in range(0,23):
    q=3*u+2
    Wn='W%d'%(m-1); Hn='H%d'%m
    d,S=DS(Wn,q); e,eS=DS(Wn,q+1); G=bord(Wn,q); hA,TA=DS(Hn,q+1); hB,TB=DS(Hn,q); gm=bord(Hn,q)
    Phi=d*TA+c*e*TB
    hJ,TJ=DS('H%d'%(j+1),u+1); dJ,SJ=DS('W%d'%j,u+1)
    if not Phi: deg.append((m,u,'Phi0',bool(d),bool(e),bool(TA),bool(TB),bool(TJ),bool(dJ))); continue
    n+=1
    for mu,x in ((2,1),(1,2)):
        P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
        if not(TJ and dJ): deg.append((m,u,'lowdeg',str(Q(P,Phi)))); break
        pred=x+3*mu-Q(5,2)-Q(mu*mu,2)+Q(hJ,TJ)-Q(3,2)*Q(SJ,dJ)
        if Q(P,Phi)!=pred: bad+=1; print('BAD',m,u,mu,Q(P,Phi),pred)
print('n',n,'bad',bad); print('deg',len(deg)); print(deg[:30])
