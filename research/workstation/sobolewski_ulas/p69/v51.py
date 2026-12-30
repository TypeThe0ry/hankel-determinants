from flint import nmod_mat, fmpz_mat
b,a=5,1
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
seq=[c(m) for m in range(1500)]
for n in (567,568,569,582,684,570):
    e=[seq[i+j] for i in range(n) for j in range(n)]
    print(n,[nmod_mat(n,n,e,p).rank() for p in (1000000007,998244353,2**61-1)],flush=True)
M=fmpz_mat(567,567,[seq[i+j] for i in range(567) for j in range(567)]); print('exact det H_567 =',M.det())
