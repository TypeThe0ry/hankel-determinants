import sys
from flint import fmpq_mat
b=int(sys.argv[1]); c=b-1
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    t=1
    while m%b==0: m//=b; t+=1
    return t
for n in map(int,sys.argv[2:]):
    H=fmpq_mat(n,n,[s(i+j) for i in range(n) for j in range(n)]); W=fmpq_mat(n,n,[w(i+j+1) for i in range(n) for j in range(n)])
    one=fmpq_mat(n,1,[1]*n); e0=fmpq_mat(n,1,[1]+[0]*(n-1))
    f=lambda M:[str(M[i,0]) for i in range(n)]
    print('n',n)
    if H.det()!=0: print(' H^-1 1 ',f(H.inv()*one)); print(' H^-1 e0',f(H.inv()*e0))
    if W.det()!=0: print(' W^-1 1 ',f(W.inv()*one)); print(' W^-1 e0',f(W.inv()*e0))
