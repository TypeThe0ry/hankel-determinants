import sys,re
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from zero_sets import zeroset
def rep(n,b):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
P={(4,3):r'0|1\d*|2[12]*',(5,3):r'0|1\d*|22*',(5,4):r'0|[12]\d*|\d*2\d*|3[13]*'}
N=int(sys.argv[1])
for (b,a),pat in P.items():
    Z=set(zeroset(b,a,N))
    bad=[n for n in range(1,N+1) if (n in Z)!=bool(re.fullmatch(pat,rep(n-1,b)))]
    print(b,a,N,'zeros',len(Z),'bad',bad,flush=True)
