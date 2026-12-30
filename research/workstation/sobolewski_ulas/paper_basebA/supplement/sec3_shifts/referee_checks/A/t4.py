from common import *
import sys
b=int(sys.argv[1]); NK=int(sys.argv[2]); NN=int(sys.argv[3])
bad=0
for k in range(NK):
    for n in range(1,NN):
        if (n,k)==(1,0): continue
        z=(h(k,n,b)==0)
        if z!=XY('H','H',n,n+k,b): bad+=1;print('main',k,n)
# count last-disjunct usage in P rows with Phi=0
cntAB=0
for j in range(150):
  for q in range(1,150):
    phi0 = XY('G','G',q,q+j,b) or XY('D','D',q,q+j+1,b)
    if not phi0: continue
    A=not XY('D','D',q,q+j,b) and not XY('H','H',q+1,q+j+2,b)
    B=not XY('D','D',q+1,q+j+1,b) and not XY('H','H',q,q+j+1,b)
    if A and B: cntAB+=1
print('b',b,'mainbad',bad,'A&B with Phi=0 count',cntAB)
