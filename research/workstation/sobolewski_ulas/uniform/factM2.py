import os,sys
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,60): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
vals=[]
for j in range(0,11):
  for u in range(0,40):
    d,S=DS('W%d'%j,u); e,eS=DS('W%d'%j,u+1); hA,TA=DS('H%d'%(j+1),u+1); hB,TB=DS('H%d'%(j+1),u)
    if not(d and e and TA and TB): continue
    Dl=Q(eS,e)-Q(S,d)
    if Dl==0: continue
    r1=Q(d*TA,c*e*TB)+1; rup=r1*(1+3*Q(S,d))/Dl
    if rup<0: vals.append((float(-rup),j,u,str(r1),str(Dl)))
vals.sort(); print(len(vals)); print(vals[:12])
