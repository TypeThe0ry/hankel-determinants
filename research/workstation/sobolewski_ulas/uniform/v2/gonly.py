exec(open('scheme.py').read().split('N=int')[0])
from collections import Counter
C=Counter(); V=Counter()
for m in range(1,300):
  for q in range(1,400):
    if ZG(m-1,q) and not ZD(m,q) and not ZD(m-1,q) and not ZD(m-1,q+1) and not ZT(m,q) and not ZT(m,q+1):
      C[((m-1)%3,q%3,(m)%3)]+=1; V[sig(m,q)]+=1
print(C); print(sorted(V.items())[:20], len(V))
