import sys, flint
from fractions import Fraction as Fr
from forms import table
b=int(sys.argv[1]); Q=int(sys.argv[2]); a=b-2
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def dd(q):
    if q==0: return (1,0)
    M=[[c(i+j+1)-c(i+j) for j in range(q)] for i in range(q)]
    d=int(flint.fmpz_mat(M).det())
    B=[r+[1] for r in M]+[[1]*q+[0]]
    return (d,-int(flint.fmpz_mat(B).det()))
def nz(p):
    x,y=Fr(p[0]),Fr(p[1])
    return (x/y,Fr(1)) if y else ((Fr(1),Fr(0)) if x else (Fr(0),Fr(0)))
D={q:nz(dd(q)) for q in range(0,b+2)}
for q in range(b+2,Q+2):
    p,r=divmod(q,b); d,t=D[p]; dp,tp=D[p+1]
    if (d,t)==(0,0): D[q]=(Fr(0),Fr(0)); continue
    if (dp,tp)==(0,0) and r!=0: D[q]=(Fr(0),Fr(0)); continue
    D[q]=nz(table(b,d,t,dp,tp)[r][0])
def rep(n):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
Z=[q for q in range(1,Q+1) if D[q]==(0,0)]
G=[q for q in range(0,Q+1) if D[q+1][0]*D[q][1]-D[q][0]*D[q+1][1]==0]
hi=set(str(k) for k in (b-3,b-2,b-1))
print('Z high:',' '.join(rep(q) for q in Z if rep(q)[0] in hi))
print('G high:',' '.join(rep(q) for q in G if rep(q)[0] in hi))
print('Z lead:',sorted(set(rep(q)[0] for q in Z)),'G lead:',sorted(set(rep(q)[0] for q in G if q)))
print('nonpow lead1 not in Z:',[rep(q) for q in range(1,Q+1) if rep(q)[0]=='1' and q not in Z][:20])
