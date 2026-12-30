import os,sys
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,50): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
def inG(m,l): return 3**(l-1)+2<=m%3**l<=3**l-3**(l-1)-1
from collections import Counter
C=Counter(); ex=[]
for t in range(0,41):
  for n in range(1,110):
    nz = DS('W%d'%t,n)[0]!=0
    win = any(inD(e) for e in range(n-1,n+t+1))
    C[(nz,win)]+=1
    if nz!=win and len(ex)<15: ex.append((t,n,nz))
print(C,ex)
def inGp(m,l): return 3**(l-1)+1<=m%3**l<=3**l-3**(l-1)-1
C2=Counter(); ex2=[]
for t in range(0,41):
  for n in range(1,110):
    nz = DS('W%d'%t,n)[0]!=0
    pred = not any(inGp(n,l) and inGp(n+t,l) for l in range(1,8))
    C2[(nz,pred)]+=1
    if nz!=pred and len(ex2)<15: ex2.append((t,n,nz))
print(C2,ex2)
