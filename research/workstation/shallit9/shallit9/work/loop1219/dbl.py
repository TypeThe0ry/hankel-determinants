from h import *
from math import gcd
a=seq(8000)
def H(n,k): return int(hank(a,n,k).det())
c=0;tot=0;ex=[]
for n in range(2,14):
    for k in range(0,60):
        h=H(n,k)
        for (N,K) in [(2*n,2*k),(2*n,2*k+1),(2*n-1,2*k),(2*n-1,2*k+1),(2*n+1,2*k),(2*n-1,2*k+2)]:
            g=H(N,K); tot+=1
            ex.append(((N-2*n,K-2*k), g%h==0, abs(g)//abs(h) if g%h==0 else None))
from collections import Counter
print(Counter((e[0],e[1]) for e in ex))
