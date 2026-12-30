# Numerical check of Lemma 2.2 (compression lemma) with random integer matrices: the ratio is always +1.
# numerical check of the compression lemma: det X = eps * det(P)^(q+1) * det(W)^m * det(Mfrak)
import random, itertools
from fractions import Fraction as Fr
from flint import fmpz_mat, fmpq_mat, fmpq
random.seed(5)
def rmat(n,lo=-3,hi=3,sym=False):
    A=[[random.randint(lo,hi) for _ in range(n)] for _ in range(n)]
    if sym:
        for i in range(n):
            for j in range(i): A[i][j]=A[j][i]
    return A
bad=0; signs={}
for trial in range(300):
    m=random.randint(1,4); q=random.randint(0,4)
    P=rmat(m); 
    if fmpz_mat(m,m,sum(P,[])).det()==0: continue
    K=rmat(m); W=rmat(q+1,sym=True)
    Wm=fmpz_mat(q+1,q+1,sum(W,[]))
    if Wm.det()==0: continue
    T=[r for r in range(m) if random.random()<0.5]
    sizes=[q if r in T else q+1 for r in range(m)]
    idx=[(r,i) for r in range(m) for i in range(sizes[r])]
    X=fmpz_mat(len(idx),len(idx),[P[r][s]*W[i][j]+K[r][s] for (r,i) in idx for (s,j) in idx])
    M=fmpq_mat(Wm).inv(); n1=q+1
    al=sum(M[i,j] for i in range(n1) for j in range(n1)); be=sum(M[q,j] for j in range(n1)); ga=M[q,q]
    Pi=fmpq_mat(fmpz_mat(m,m,sum(P,[]))).inv(); Kq=fmpq_mat(fmpz_mat(m,m,sum(K,[])))
    KP=Kq*Pi; t=len(T); Mf=fmpq_mat(m+t,m+t)
    for i in range(m):
        for j in range(m): Mf[i,j]=(1 if i==j else 0)+al*KP[i,j]
        for jj,j in enumerate(T): Mf[i,m+jj]=be*KP[i,j]
    for ii,i in enumerate(T):
        for j in range(m): Mf[m+ii,j]=be*Pi[i,j]
        for jj,j in enumerate(T): Mf[m+ii,m+jj]=ga*Pi[i,j]
    rhs=fmpq(fmpz_mat(m,m,sum(P,[])).det())**(q+1)*fmpq(Wm.det())**m*Mf.det()
    lhs=fmpq(X.det())
    if rhs==0 and lhs==0: continue
    if rhs==0 or (lhs/rhs not in (1,-1)): bad+=1; continue
    signs.setdefault((m,t),set()).add(int(lhs/rhs))
print('bad',bad,'signs by (m,|T|):',signs)
