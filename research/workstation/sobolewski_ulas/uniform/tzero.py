import os,sys
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for m_ in range(1,50): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
from collections import Counter
data=[(k,n,DS('H%d'%k,n)[1]!=0) for k in range(1,41) for n in range(1,100)]
def fam(a,b2):
    def inA(m,l): return 3**(l-1)+a<=m%3**l<=3**l-3**(l-1)+b2
    return inA
best=[]
for a in (0,1,2,3):
  for b2 in (-3,-2,-1,0,1):
    for sh1 in (-1,0,1):
      for sh2 in (-1,0,1):
        inA=fam(a,b2)
        bad=sum(1 for k,n,nz in data if nz != (not any(inA(n+sh1,l) and inA(n+k+sh2,l) for l in range(1,7))))
        best.append((bad,a,b2,sh1,sh2))
best.sort(); print(best[:5], len(data))
