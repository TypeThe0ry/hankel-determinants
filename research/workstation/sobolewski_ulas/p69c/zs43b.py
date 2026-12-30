import sys
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from zero_sets import zeroset
def rep(n,b):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s
b,a,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
Z=zeroset(b,a,N); S=set(Z)
print('ZEROS',' '.join(rep(n,b) for n in Z))
print('NONZEROS',' '.join(rep(n,b) for n in range(1,N+1) if n not in S))
