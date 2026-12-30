# zero blocks of det H^{(k)}_n in coordinates (M=n, L=n+k); prints maximal square blocks
import sys
from flint import fmpz_mat
b=int(sys.argv[1]); NM=int(sys.argv[2]); LM=int(sys.argv[3])
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
S=[s(m) for m in range(2*LM+5)]
Zr={}
for n in range(1,NM+1):
    for L in range(n,LM+1):
        k=L-n
        Zr[(n,L)]=(fmpz_mat(n,n,[S[i+j+k] for i in range(n) for j in range(n)]).det()==0)
seen=set(); out=[]
for n in range(1,NM+1):
    for L in range(n,LM+1):
        if Zr[(n,L)] and (n,L) not in seen:
            # grow square
            sz=1
            while n+sz<=NM and L+sz<=LM and all(Zr.get((n+a,L+c),False) for a in range(sz+1) for c in range(sz+1)): sz+=1
            trunc = (n+sz>NM or L+sz>LM)
            for a in range(sz):
                for c in range(sz): seen.add((n+a,L+c))
            out.append((n,L,sz,'?' if trunc else ''))
print('b=%d blocks (n_min, L_min=n+k, size):'%b, ' '.join('(%d,%d,%d%s)'%x for x in out))
