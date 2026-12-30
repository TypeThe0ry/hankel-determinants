# (5,1): det H_n modulo two primes for 2826 <= n <= 2836 (zero pair delta_q=tau_q=0 at q=566..569 forces zeros).
from flint import nmod_mat
b,a=5,1
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
seq=[c(m) for m in range(2*2840)]
for n in range(2826,2837):
    e=[seq[i+j] for i in range(n) for j in range(n)]
    print(n,[int(nmod_mat(n,n,e,P).det()==0) for P in (2**61-1,1000000007)],flush=True)
