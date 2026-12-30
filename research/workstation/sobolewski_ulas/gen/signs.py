import sys
from flint import fmpz_mat
b=int(sys.argv[1]); NM=int(sys.argv[2]); KM=int(sys.argv[3])
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
S=[s(m) for m in range(2*NM+KM+5)]
sg=lambda x:(x>0)-(x<0)
h={}
for n in range(0,NM+1):
    for k in range(0,KM+1):
        h[(n,k)]=sg(int(fmpz_mat(n,n,[S[i+j+k] for i in range(n) for j in range(n)]).det())) if n else 1
# test: sign h^{(k+2)}_{n-1} = - sign h^{(k)}_n when both nonzero ; and print sign tables
for k in range(0,KM-1):
    bad=[n for n in range(2,NM+1) if h[(n,k)] and h[(n-1,k+2)] and h[(n-1,k+2)]!=-h[(n,k)]]
    print('b',b,'k',k,'violations of sign h(k+2)_{n-1} = -sign h(k)_n:',bad[:10])
for k in range(0,min(KM,7)+1):
    print('k=%d '%k+''.join('+0-'[1-h[(n,k)]] for n in range(0,NM+1)))
