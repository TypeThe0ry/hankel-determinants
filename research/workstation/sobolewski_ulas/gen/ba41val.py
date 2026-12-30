import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
b,a,NM=4,1,int(sys.argv[1])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
def dt(q,f):
    if q==0: return (1,0)
    M=fmpz_mat(q,q,[f(i+j) for i in range(q) for j in range(q)]); D=int(M.det())
    return D, int((M+fmpz_mat(q,q,[1]*(q*q))).det())-D
def v(p,t):
    t=Fr(t); n,dn=t.numerator,t.denominator;k=0
    if n==0: return 99
    while n%p==0:n//=p;k+=1
    while dn%p==0:dn//=p;k-=1
    return k
def b4(n):
    s=''
    while n: s=str(n%4)+s; n//=4
    return s
HS=[dt(n,c) for n in range(NM+1)]; DT=[dt(n,d) for n in range(NM+2)]
import pickle; pickle.dump((HS,DT),open('/tmp/claude-0/s/248257524171/scratchpad/ba41.pkl','wb'))
print('n base4 | v2H v2S v2th | v3H v3S v3th | sgnH sgnS | v2x v3x (x=delta/tau of Delta_n)')
for n in range(1,NM+1):
    H,S=HS[n]; th=Fr(H,S); x=Fr(DT[n][0],DT[n][1])
    print(n,b4(n),'|',v(2,H),v(2,S),v(2,th),'|',v(3,H),v(3,S),v(3,th),'|','+' if H>0 else '-' if H<0 else 0,'+' if S>0 else '-','|',v(2,x),v(3,x))
