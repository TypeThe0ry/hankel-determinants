# Proposition 4.6 of the note: for H1_n=[s_b(i+j+1)]_{i,j<n}, h_n=det H1_n, S1(n)=1^T adj(H1_n) 1, W_q=[1+nu_b(i+j+1)],
# D_q=det W_q, S_q=1^T adj(W_q) 1:
#   S1(bq) = eps*(b-1)^((b-1)q) * D_q^(b-1) * S1(q),
#   2 h_{bq} = eps*(b-1)^((b-1)q) * D_q^(b-2) * ( 2 D_q (h_q + (b-1) S1(q)) - b S_q S1(q) ),   eps = +-1 (the same in both).
from flint import fmpz_mat
def run(b,QM):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def nu(m):
        c=0
        while m%b==0: m//=b;c+=1
        return c
    def dS(n,f):
        if n==0: return (1,0)
        M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det())
        return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
    bad=[]
    for q in range(0,QM+1):
        h,S1=dS(q,lambda m:s(m+1)); D,S=dS(q,lambda m:1+nu(m+1)); H,T=dS(b*q,lambda m:s(m+1))
        f=(b-1)**((b-1)*q)
        a1=f*D**(b-1)*S1; a2=f*(D**(b-2) if (b>2 or True) else 1)*(2*D*(h+(b-1)*S1)-b*S*S1)
        if not ((T,2*H)==(a1,a2) or (T,2*H)==(-a1,-a2)): bad.append(q)
    print('b=%d q<=%d failures:'%(b,QM),bad)
for b,QM in ((3,30),(4,25),(5,22),(6,18),(7,15)): run(b,QM)
