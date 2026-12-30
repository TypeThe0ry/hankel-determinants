import sys
from flint import fmpq_mat
b=int(sys.argv[1]); ns=[int(x) for x in sys.argv[2:]]
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    t=1
    while m%b==0: m//=b; t+=1
    return t
for n in ns:
    H1=fmpq_mat(n,n,[s(i+j+1) for i in range(n) for j in range(n)])
    W=fmpq_mat(n,n,[w(i+j+1) for i in range(n) for j in range(n)])
    H0=fmpq_mat(n,n,[s(i+j) for i in range(n) for j in range(n)])
    one=fmpq_mat(n,1,[1]*n)
    v=H1.inv()*one
    print('n=%d v='%n,[str(v[i,0]) for i in range(n)])
    print('   W v=',[str(x) for x in (W*v).entries()],' H0 v=',[str(x) for x in (H0*v).entries()])
