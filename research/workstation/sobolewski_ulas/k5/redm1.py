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
def sol1(A):
    n=A.nrows(); return A.solve(fmpz_mat(n,1,[1]*n))
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
cnt=0
for q in range(1,14):
    W0=mat(q,lambda i,j:1+nu(i+j+1)); W1=mat(q,lambda i,j:1+nu(i+j+2)); H1=mat(q,lambda i,j:s(i+j+1))
    D0,D1,h1=W0.det(),W1.det(),H1.det()
    if D0==0 or D1==0 or h1==0: continue
    x0,x1,xh=sol1(W0),sol1(W1),sol1(H1)
    sg=sum(x0[i,0] for i in range(q)); s1=sum(x1[i,0] for i in range(q)); ph=sum(xh[i,0] for i in range(q))
    g=x1[q-1,0]; ps=ph/(1-b*ph)
    for k in range(2,b):
        tau=(sg*(b-k)*(b-k+1)-s1*k*(k-1))/(2*c)
        dH=mat(b*q,lambda i,j:s(i+j+k)).det(); dm=mat(b*q-1,lambda i,j:s(i+j+k)).det()
        if dH==0: continue
        pred=(g/c)**2*ps/(1+(2*b-k-tau)*ps)
        r=fmpq(int(dm),int(dH))
        if r!=pred: print("  mismatch",q,k,r,pred,r/pred if pred else None); continue
        cnt+=1
    print(q, 'inDuD+1' if inD(q) or inD(q-1) else '', 'g=',g)
print('ok',cnt)
