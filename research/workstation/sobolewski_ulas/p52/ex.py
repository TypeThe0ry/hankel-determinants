# exploration (5,2): floats
N=200000
phi=lambda x:-(x*x-x+1)/(x**3+5); psi=lambda x:(x-1)/(3*(x+2))
X={1:0.0}
Q=N//5+3
# x_2..: need q=0 formulas with delta0=1,tau0=0 -> use exact small values from direct computation
import fractions
def c(m):
    t=0
    while m: t+=(m%5==2); m//=5
    return t
import sympy as sp
for q in range(1,6):
    D=sp.Matrix(q,q,lambda i,j:c(i+j+1)-c(i+j)); B=D.row_join(sp.ones(q,1)).col_join(sp.ones(1,q).row_join(sp.zeros(1,1)))
    X[q]=float(D.det())/float(-B.det())
for q in range(6,Q):
    m,r=divmod(q,5)
    X[q]=[X[m]/5,phi(X[m]),psi(X[m]),psi(X[m+1]),phi(X[m+1])][r]
inc=[lambda x,y:(x**3+2*x+1)/(x**4+5*x*x+5)]*2+[lambda x,y:x/(x*x+x+1),lambda x,y:1/3,lambda x,y:y/(y*y+y+1)]
T={}
for n in range(1,6):
    H=sp.Matrix(n,n,lambda i,j:c(i+j)); B=H.row_join(sp.ones(n,1)).col_join(sp.ones(1,n).row_join(sp.zeros(1,1)))
    T[n]=float(H.det())/float(-B.det())
for n in range(6,N+1):
    q,r=divmod(n,5); n0=-(-n//5)
    T[n]=T[n0]+inc[r](X[q],X[q+1])
xs=[X[q] for q in range(1,Q)]
print('x range',min(xs),max(xs), [X[q] for q in range(1,8)])
s=sorted((T[n],n) for n in range(2,N+1)); print('smallest theta',s[:12])
