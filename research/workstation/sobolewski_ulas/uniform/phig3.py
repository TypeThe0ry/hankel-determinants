exec(open('phiz.py').read().split('C=Counter()')[0])
from collections import Counter
C=Counter()
for m in range(1,28):
  for q in range(0,60):
    d,e=Dw(m-1,q),Dw(m-1,q+1); T0,T1=Th(m,q),Th(m,q+1)
    Phi=d*T1+2*e*T0; R=2**q*Gw(m-1,q)*Dw(m,q)
    C[('eq' if Phi==R else ('neg' if Phi==-R else 'BAD'), q%2, m%2)]+=1
print(C)
