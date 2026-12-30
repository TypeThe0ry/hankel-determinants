# det H_n mod p for a=b-3, n<=N, via incremental LU-free approach: compute det of leading principal minors? H_n not nested in Gaussian sense, use flint nmod_mat
import sys, flint, pickle
b=int(sys.argv[1]); N=int(sys.argv[2]); a=b-3
HS,INFO,DS=pickle.load(open(f'ex{b}.pkl','rb'))
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
cs=[c(m) for m in range(2*N)]
for p in [int(x) for x in sys.argv[3:]]:
    bad=[]
    for n in range(1,N+1):
        M=flint.nmod_mat(n,n,[cs[i+j] for i in range(n) for j in range(n)],p)
        z=(M.det()==0); tz=(HS[n][0]==0)
        if z!=tz: bad.append(n)
    print(p,'mismatch',len(bad),bad[:10])
