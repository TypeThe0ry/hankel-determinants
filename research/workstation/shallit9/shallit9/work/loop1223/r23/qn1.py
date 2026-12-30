import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
from flint import fmpz_mat, fmpz
import mpmath as mp
a=seq(2000); k=0
def H(n): return fmpz_mat(n,n,[a[k+i+j] for i in range(n) for j in range(n)]).det() if n>0 else fmpz(1)
def Q1(n):  # det of rows a_{i..i+n} (i<n) plus row of ones
    if n==0: return fmpz(1)
    return fmpz_mat(n+1,n+1,[a[k+i+j] for i in range(n) for j in range(n+1)]+[1]*(n+1)).det()
N=80
Hs=[H(n) for n in range(0,2*N+3)]
Qs=[Q1(n) for n in range(0,2*N+2)]
# check identity S_n H_{n-1} - S_{n-1} H_n = +- Q_{n-1}(1)^2 where S_n = det(K_n + J) - H_n
def S(n): return fmpz_mat(n,n,[a[k+i+j]+1 for i in range(n) for j in range(n)]).det()-Hs[n]
ok=all(abs(S(n)*Hs[n-1]-S(n-1)*Hs[n])==Qs[n-1]**2 for n in range(2,40))
print('CD identity |S_n H_{n-1}-S_{n-1}H_n| = Q_{n-1}(1)^2 for n<40:',ok)
mp.mp.dps=60
found=0
for n in range(8,N):
    vec=[mp.log(abs(mp.mpf(int(x)))) for x in (Qs[2*n],Qs[n],Qs[n-1],Qs[n+1],Hs[2*n],Hs[n],Hs[n+1],Hs[n-1],Qs[2*n+1])]
    if any(v==0 for v in vec): continue
    rel=mp.pslq(vec+[mp.log(2),mp.log(3)],maxcoeff=20,maxsteps=10**5)
    if rel: found+=1; print(n,rel)
print('n with small multiplicative relation:',found)
print('sample log10|Q_n(1)|:',[round(float(mp.log10(abs(mp.mpf(int(Qs[n]))))),1) for n in (10,20,40,80)])
