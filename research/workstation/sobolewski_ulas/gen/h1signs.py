import sys
from flint import fmpz_mat
for b,NM in ((3,84),(4,70),(5,130),(6,80),(7,60),(8,70)):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    S=[s(m) for m in range(2*NM+8)]
    sg=lambda x: (x>0)-(x<0)
    h={n:sg(int(fmpz_mat(n,n,[S[i+j+1] for i in range(n) for j in range(n)]).det())) if n else 1 for n in range(0,NM+3)}
    pat={}
    for e in range(1,NM):
        if not inD(e): continue
        key=('e=0' if e%b==0 else 'e=b-1')
        v=(h[e-1]*h[e],h[e]*h[e+1],h[e+1]*h[e+2])
        pat.setdefault(key,set()).add(v)
    print(b,pat)
