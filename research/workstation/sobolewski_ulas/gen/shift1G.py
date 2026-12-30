import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
b=int(sys.argv[1]); QM=int(sys.argv[2]); c=b-1
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    k=1
    while m%b==0: m//=b;k+=1
    return k
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
def dS(n,f):
    if n<=0: return (1,0)
    M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det())
    return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
def bord(q,f):
    if q==0: return 1
    return int(fmpz_mat(q+1,q+1,[(f(i+j) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det())
for q in range(1,QM+1):
    if not inD(q): continue
    hq,Tq=dS(q,lambda x:s(x+1)); h1,T1=dS(q+1,lambda x:s(x+1)); Dq,Sq=dS(q,lambda x:w(x+1)); D1,S1=dS(q+1,lambda x:w(x+1))
    E0,F0=dS(q,lambda x:w(x+2)); E1,F1=dS(q+1,lambda x:w(x+2))
    G=bord(q,lambda x:w(x+1)); gam=bord(q,lambda x:s(x+1))
    print('q=%d: T1/T=%s gam/T=%s th-th1=%s | D=%d D+=%d G=%d S=%d S+=%d | W1: D1_q=%d S1_q=%d D1_q+1=%d | G/D=%s D+/D=%s D1/D=%s G/D1=%s'%(q,Fr(T1,Tq),Fr(gam,Tq),Fr(hq,Tq)-Fr(h1,T1),Dq,D1,G,Sq,S1,E0,F0,E1,Fr(G,Dq),Fr(D1,Dq),Fr(E0,Dq),Fr(G,E0)))
