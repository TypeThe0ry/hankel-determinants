# For digit a in base b: explore the non-circulant steps n=bq+rho.  Prints delta_n, tau_n divided by G_q^2 when divisible,
# and tries to fit them as forms of degree deg in (delta_p,tau_p), p=q or q+1.
import sys, itertools
from flint import fmpz_mat, fmpq_mat, fmpq
b,a,QMAX=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
def dt(q):
    if q==0: return (1,0)
    M=fmpz_mat(q,q,[d(i+j) for i in range(q) for j in range(q)]); D=int(M.det())
    return D, int((M+fmpz_mat(q,q,[1]*(q*q))).det())-D
def G(q):
    if q==0: return 1
    return int(fmpz_mat(q+1,q+1,[d(i+j) if j<q else 1 for i in range(q+1) for j in range(q+1)]).det())
N=b*QMAX+b
DT=[dt(q) for q in range(N+1)]; GG=[G(q) for q in range(QMAX+2)]
print('G zeros q<=%d:'%QMAX,[q for q in range(QMAX+1) if GG[q]==0])
def fit(vals, basis):  # least-squares exact: solve for rational coeffs with first len(basis) rows, verify rest
    k=len(basis[0])
    for start in range(len(vals)-k+1):
        A=fmpq_mat(k,k,[fmpq(basis[start+i][j]) for i in range(k) for j in range(k)])
        if A.det()!=0:
            x=A.solve(fmpq_mat(k,1,[fmpq(v) for v in vals[start:start+k]]))
            co=[x[i,0] for i in range(k)]
            ok=all(sum(co[j]*basis[i][j] for j in range(k))==vals[i] for i in range(len(vals)))
            return co if ok else None
    return None
for rho in range(1,b):
    for pname,sh in (('q',0),('q+1',1)):
        for deg in (1,2,3):
            for which,name in ((0,'delta'),(1,'tau')):
                vals=[];basis=[]
                for q in range(1,QMAX+1):
                    if GG[q]==0: continue
                    n=b*q+rho; v=fmpq(DT[n][which])/fmpq(GG[q])**2*(-1)**q
                    x,y=DT[q+sh]
                    vals.append(v); basis.append([x**(deg-i)*y**i for i in range(deg+1)])
                co=fit(vals,basis)
                if co: print('rho=%d  (-1)^q %s_n/G_q^2 = form deg %d in (delta,tau)_%s, coeffs'%(rho,name,deg,pname),[str(t) for t in co])
