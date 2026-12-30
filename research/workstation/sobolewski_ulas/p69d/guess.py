import sys,re
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from zero_sets import zeroset
def digs(n,b):
    s=[]
    while n: s.append(n%b); n//=b
    return s[::-1]
def pred(n,b):
    m=n-1
    if m==0: return True
    D=digs(m,b)
    if D[0]==1: return True
    if any(2<=x<=b-3 for x in D): return True
    return D[0]==b-2 and all(x in (1,b-2) for x in D)
N=int(sys.argv[1])
for b in (4,5,6,7,8):
    Z=set(zeroset(b,b-1,N)); bad=[n for n in range(1,N+1) if (n in Z)!=pred(n,b)]
    print(b,len(Z),'bad',bad[:20],flush=True)
