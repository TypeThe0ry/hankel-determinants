# b=3,k=5: verify residue formulas for det H^(5)_n
from flint import fmpz_mat, fmpq
b=3;c=2
def nu(x):
    k=0
    while x%b==0: x//=b;k+=1
    return k
def s(x):
    t=0
    while x: t+=x%b; x//=b
    return t
def inD(x):
    if x<0: return False
    while x:
        if x%b not in (0,b-1): return False
        x//=b
    return True
def mat(f,n): return fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
def DS(f,n):
    if n==0: return 1,0
    A=mat(f,n); d=A.det()
    B=fmpz_mat(n+1,n+1,[(A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return d,-B.det()
def bord(f,p):  # det [A_{(p+1)x p} | 1]
    return fmpz_mat(p+1,p+1,[(f(i,j) if j<p else 1) for i in range(p+1) for j in range(p+1)]).det()
def gam(f,p):  # e^T adj(A_{p+1}) 1 with e last unit vector
    n=p+1;A=mat(f,n)
    # adj(A) 1 component n-1 = det of A with last column replaced... use cofactor: e^T adj 1 = sum_j adj[n-1][j] = sum_j C[j][n-1] = det(A with column n-1 replaced by 1)
    return fmpz_mat(n,n,[(1 if j==n-1 else A[i,j]) for i in range(n) for j in range(n)]).det()
W1=lambda i,j:1+nu(i+j+2); W2=lambda i,j:1+nu(i+j+3)
H1=lambda i,j:s(i+j+1); H2=lambda i,j:s(i+j+2); H5=lambda i,j:s(i+j+5)
N=130
for n in range(1,N):
    q,r=divmod(n,3)
    h=mat(H5,n).det()
    if r==0:
        d2,s2=DS(W2,q); d1,s1=DS(W1,q); hh,TT=DS(H2,q)
        # 2 D2 D1 (h2 + lam T2), lam=1+(s2/d2-s1/d1)/2  -> 2*[D2 D1 h2 + T2 (D2 D1 + (S2 D1 - S1 D2)/2)]
        f=2*d2*d1*hh+TT*(2*d2*d1+s2*d1-s1*d2)
        tag='r0'
    elif r==2:
        d2,s2=DS(W2,q); d1,s1=DS(W1,q+1); hh,TT=DS(H2,q+1)
        f=2*d2*d1*hh+TT*(2*d2*d1+s2*d1-s1*d2); tag='r2'
    else:
        d2,s2=DS(W2,q); d1,s1=DS(W1,q); e1,_=DS(W1,q+1); g1=bord(W1,q)
        hA,TA=DS(H2,q+1); hB,TB=DS(H2,q); gm=gam(H2,q)
        # D1*det = D1(h_{q+1}+lam T_{q+1}) + c D1_{q+1}(h_q+lam T_q) - G1^2 T_q/D1 - 2 G1 gam  (lam with D2)
        # multiply by 2*D2*D1:
        f=None
        if d1!=0 and d2!=0:
            lam=1+(fmpq(s2,d2)-fmpq(s1,d1))/2
            a=-fmpq(g1,d1); dl=fmpq(e1,d1)
            f=hA+lam*TA+c*dl*hB+lam*c*dl*TB-a*a*TB+2*a*gm
        tag='r1'
    ratio = (fmpq(h, f) if f not in (None,0) else None)
    print(n,tag,'H5', 'nz' if h else '0', 'f', ('-' if f is None else ('nz' if f else '0')), 'ratio', ratio)
