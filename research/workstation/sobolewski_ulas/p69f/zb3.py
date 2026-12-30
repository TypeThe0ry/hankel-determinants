import sys
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from zero_sets import zeroset
def rep(n,b):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
for b in (6,7,8,9):
    a=b-3; N=700
    Z=set(zeroset(b,a,N))
    print(b,a,'nonzero m:',' '.join(rep(n-1,b) for n in range(1,N+1) if n not in Z),flush=True)
