import sys
from flint import fmpz_mat, fmpz
b=int(sys.argv[1]); c=b-1; Q=int(sys.argv[2])
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def nu(m):
    k=0
    while m%b==0: m//=b;k+=1
    return k
def mat(n,f,m=None):
    m=n if m is None else m
    return fmpz_mat(n,m,[f(i,j) for i in range(n) for j in range(m)])
def adjsum(A):
    n=A.nrows()
    B=fmpz_mat(n+1,n+1,[ (A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return -B.det()
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
def fac(x):
    x=int(x)
    if x==0: return '0'
    sg='-' if x<0 else ''; x=abs(x); out=[]
    for p in [2,3,5,7,11,13]:
        e=0
        while x%p==0: x//=p;e+=1
        if e: out.append('%d^%d'%(p,e))
    if x>1: out.append(str(x))
    return sg+'*'.join(out)
for q in range(1,Q):
    tag='D' if inD(q) else ('D+1' if inD(q-1) else '')
    D=mat(q,lambda i,j:1+nu(i+j+1)).det(); D1=mat(q-1,lambda i,j:1+nu(i+j+2)).det()
    T=adjsum(mat(q,lambda i,j:s(i+j+1))); h=mat(q,lambda i,j:s(i+j+1)).det()
    print('q',q,tag,'Dq',D,'D1_{q-1}',D1,'Tq',T,'hq',h)
    for k in range(2,b):
        row=[]
        for j in range(k-2,k+2):
            if j<1: continue
            d=mat(b*q-j,lambda i,jj:s(i+jj+k)).det()
            row.append('j=%d:%s'%(j,fac(d)))
        print('  k',k,' '.join(row))
