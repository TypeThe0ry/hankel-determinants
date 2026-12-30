import sys
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from zero_sets import zeroset
def rep(n,b):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s
for b,a in [(4,3),(5,3),(5,4)]:
    Z=zeroset(b,a,300); S=set(Z)
    NZ=[n for n in range(1,301) if n not in S]
    print(b,a,len(Z),'nonzeros:',[rep(n,b) for n in NZ][:80],flush=True)
