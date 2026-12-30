import sys
from flint import fmpz_mat, fmpq
b=int(sys.argv[1]); c=b-1
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def nu(m):
    k=0
    while m%b==0: m//=b;k+=1
    return k
def mat(n,f): return fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
def gram(A):
    n=A.nrows(); X=A.solve(fmpz_mat(n,1,[1]*n)); return sum(X[i,0] for i in range(n))
cnt=0
for q in range(1,14):
    W0=mat(q,lambda i,j:1+nu(i+j+1)); W1=mat(q,lambda i,j:1+nu(i+j+2)); H1=mat(q,lambda i,j:s(i+j+1))
    D0,D1,h1=W0.det(),W1.det(),H1.det()
    if D0==0 or D1==0 or h1==0: continue
    sg,s1,ph=gram(W0),gram(W1),gram(H1)
    for k in range(1,b):
        tau=(sg*(b-k)*(b-k+1)-s1*k*(k-1))/(2*c)
        F=c**((b-1)*q)*D0**(b-k)*D1**(k-1)*h1*(1+(b-k-tau)*ph)
        dH=mat(b*q,lambda i,j:s(i+j+k)).det()
        assert F==dH or F==-dH,(q,k,F,dH)
        cnt+=1
print('formula ok b=%d cases=%d'%(b,cnt))
