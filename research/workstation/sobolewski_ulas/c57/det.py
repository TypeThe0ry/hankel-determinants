# compare criterion with H(n,2zeta) mod a prime p = 1 mod d (zeta of order d in F_p), n<=N
import flint, sys
from chk import nonvan
def s(v,t,p): return sum(pow(t,j,p) for j in range(v.bit_length()) if v>>j&1)%p
bad=0
for d,p in [(2,1000003),(3,1000033),(4,1000033),(5,1000151),(6,1000033)]:
    assert (p-1)%d==0
    g=2
    while True:
        z=pow(g,(p-1)//d,p)
        if all(pow(z,d//q,p)!=1 for q in range(2,d+1) if d%q==0 and all(q%r for r in range(2,q))): break
        g+=1
    t=2*z%p
    for n in range(2,int(sys.argv[1])):
        D=flint.nmod_mat(n,n,[s(i+j,t,p) for i in range(n) for j in range(n)],p).det()
        if (int(D)!=0)!=nonvan(n,d): bad+=1; print('bad',d,n,int(D))
print('det mismatches',bad)
