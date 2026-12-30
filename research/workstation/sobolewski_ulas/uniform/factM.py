import os,sys
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,60): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
def rec(m,q):
    Wn='W%d'%(m-1); Hn='H%d'%m
    d,S=DS(Wn,q); e,eS=DS(Wn,q+1); hA,TA=DS(Hn,q+1); hB,TB=DS(Hn,q); G=bord(Wn,q); gm=bord(Hn,q)
    return d,S,e,eS,hA,TA,hB,TB,G,gm
for j in (1,2,3,4):
  m=3*j+1
  for u in range(0,12):
    q=3*u
    d,S,e,eS,hA,TA,hB,TB,G,gm=rec(m,q)
    if not(d and e and TA and TB): continue
    rp=Q(d*TA,c*e*TB); bp=Q(hB,TB)-Q(hA,TA)
    l=rec(j+1,u)  # lower pair (H^{j+1},W^j) at u
    ld,lS,le,leS,lhA,lTA,lhB,lTB,lG,lgm=l
    if not(ld and le and lTA and lTB): print(m,q,'r1',rp+1,'beta',bp,'lowdeg'); continue
    lrp=Q(ld*lTA,c*le*lTB); sj=Q(lS,ld)
    print(m,q,'r1',rp+1,'beta',bp,'| low r1',lrp+1,'sj',sj,'sj1',Q(leS,le),'ratio',(rp)/(lrp+1) if lrp!=-1 else None)
