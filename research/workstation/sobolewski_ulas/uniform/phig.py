exec(open('phiz.py').read().split('C=Counter()')[0])
from fractions import Fraction as Fr
for m in range(1,8):
  row=[]
  for q in range(0,14):
    d,e=Dw(m-1,q),Dw(m-1,q+1); T0,T1=Th(m,q),Th(m,q+1); G=Gw(m-1,q); g=gam(m,q)
    Phi=d*T1+2*e*T0
    row.append(str(Fr(int(Phi),int(G))) if G!=0 else ('0' if Phi==0 else 'X'))
  print(m,row)
