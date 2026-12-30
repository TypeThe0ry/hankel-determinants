exec(open('phiz.py').read().split('C=Counter()')[0])
from collections import Counter
from fractions import Fraction as Fr
def Sw(t,n):
    if n==0: return 0
    M=flint.fmpz_mat(n+1,n+1,[ (w(i+j+t+1) if (i<n and j<n) else (0 if (i==n and j==n) else 1)) for i in range(n+1) for j in range(n+1)])
    return -M.det()
C=Counter(); sig=Counter()
for k in range(1,25):
  for n in range(1,45):
    t=Th(k,n); g=2**(n-1)*Gw(k,n-1)
    C[('T', 'eq' if t==g else ('neg' if t==-g else 'BAD'))]+=1
    ga=gam(k,n); D=Dw(k,n); S=Sw(k,n); r=2**n*D-3*2**(n-1)*S
    C[('gam','eq' if ga==r else ('neg' if ga==-r else 'BAD'))]+=1
    if D!=0: sig[Fr(int(S),int(D))==Fr(2,3)]+=1
print(C, sig)
