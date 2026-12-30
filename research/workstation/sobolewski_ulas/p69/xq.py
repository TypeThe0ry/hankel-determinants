import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
b,a,Q=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
def dt(q):
    M=fmpz_mat(q,q,[d(i+j) for i in range(q) for j in range(q)]); D=int(M.det())
    return D, int((M+fmpz_mat(q,q,[1]*(q*q))).det())-D
X={}
for q in range(1,Q+1):
    D,T=dt(q); X[q]=('inf' if T==0 else Fr(D,T))
vals=sorted(set(str(v) for v in X.values()))
print(len(vals),vals)
def digs(q):
    s=''
    while q: s=str(q%b)+s; q//=b
    return s
for v in vals:
    print(v, [digs(q) for q in X if str(X[q])==v][:12])
