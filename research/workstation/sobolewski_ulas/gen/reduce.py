# Block reduction for n = b*q (base b):  H_n ~ [[T0, 1(1x1)^T],[(1x1)1^T, A (x) W]]
#   T0 = H_q, W = (b-1)*(U + N_q), N_q = [nu_b(i+j+1)], A = (b-1)x(b-1) with A[r][b-r] = -1, A[r][b-r+1] = +1 (r=1..b-1, cols 1..b-1)
# and N_{bq} = P (x) (U + N_q), P = antidiagonal permutation.  Checks ranks mod p.
from flint import nmod_mat
p=(1<<61)-1
def sd(n,b):
    s=0
    while n: s+=n%b; n//=b
    return s
def nu(m,b):
    v=0
    while m%b==0: m//=b; v+=1
    return v
def rk(M): 
    n=len(M); return nmod_mat(n,len(M[0]),[x%p for row in M for x in row],p).rank()
bad=0
for b in (3,4,5,6):
    for q in range(1,40):
        n=b*q
        H=[[sd(i+j,b) for j in range(n)] for i in range(n)]
        T0=[[sd(i+j,b) for j in range(q)] for i in range(q)]
        W=[[(b-1)*(1+nu(i+j+1,b)) for j in range(q)] for i in range(q)]
        A=[[0]*(b-1) for _ in range(b-1)]
        for r in range(1,b):
            A[r-1][b-r-1]=-1
            if r>=2: A[r-1][b-r]=1
        R=[[0]*n for _ in range(n)]
        for i in range(q):
            for j in range(q): R[i][j]=T0[i][j]
            for j in range(q,n): R[i][j]=1; R[j][i]=1
        for r in range(b-1):
            for c in range(b-1):
                for i in range(q):
                    for j in range(q): R[q+r*q+i][q+c*q+j]=A[r][c]*W[i][j]
        if rk(H)!=rk(R): bad+=1; print('rank mismatch',b,q,rk(H),rk(R))
        # N recursion
        Nn=[[nu(i+j+1,b) for j in range(n)] for i in range(n)]
        ok=all(Nn[b*i+r][b*j+c]==((1+nu(i+j+1,b)) if r+c==b-1 else 0) for i in range(q) for j in range(q) for r in range(b) for c in range(b))
        if not ok: bad+=1; print('N recursion fails',b,q)
print('reduction checks done, failures:',bad)
