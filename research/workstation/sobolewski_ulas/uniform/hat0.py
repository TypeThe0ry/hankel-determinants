import os,sys,json; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t in range(0,40): F['W%d'%t]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t)
for m in range(1,41): F['H%d'%m]=(lambda mm:(lambda i,j:s(i+j+mm)))(m)
def th(Hn,n):
    h,T=DS(Hn,n); return Q(h,T) if T else None
def sg(Wn,n):
    d,S=DS(Wn,n); return Q(S,d) if d else None
for m in (2,5,8,11):
  j=(m-2)//3
  for u in range(0,9):
    q=3*u+2
    Wn='W%d'%(m-1); Hn='H%d'%m
    d,S=DS(Wn,q); e,eS=DS(Wn,q+1); G=bord(Wn,q); hA,TA=DS(Hn,q+1); hB,TB=DS(Hn,q); gm=bord(Hn,q)
    Phi=d*TA+c*e*TB
    if not(d and e and TA and TB and Phi): continue
    L=dict(thH=th('H%d'%(j+1),u+1), sJ1u=sg('W%d'%(j+1),u), sJ1u1=sg('W%d'%(j+1),u+1), sJu=sg('W%d'%j,u), sJu1=sg('W%d'%j,u+1), sJu2=sg('W%d'%j,u+2))
    hat=dict(thq=Q(hB,TB),thq1=Q(hA,TA),sq=Q(S,d),sq1=Q(eS,e),Y=Q(G*gm,Phi),TAB=Q(TA,TB),ed=Q(e,d))
    print(m,u,{k:str(v) for k,v in hat.items()},{k:str(v) for k,v in L.items()})
