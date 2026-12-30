import ast
from flint import fmpz_mat, fmpz
from sympy import factorint
lines=open('sib.log').read().splitlines()
def fixed(m,N):
    w=[1]
    while len(w)<N: w=[c for x in w for c in m[x]]
    return w[:N]
for L in lines:
    s=ast.literal_eval(L.split(' zero-free')[0]); m={i+1:s[i] for i in range(4)}
    w=fixed(m,200)
    maxp=[]
    for n in range(1,31):
        d=int(fmpz_mat([[w[i+j] for j in range(n)] for i in range(n)]).det())
        f=factorint(abs(d),limit=10**6)
        maxp.append(max(f) if f else 1)
    smooth=sum(1 for x in maxp if x<=7)
    print(s,'n<=30 with H_n(0) 7-smooth:',smooth,' largest prime factor at n=30:',maxp[-1])
