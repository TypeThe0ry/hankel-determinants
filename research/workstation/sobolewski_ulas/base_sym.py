from sympy import symbols, Matrix, simplify, factor, Rational
w=symbols('w0:4')
def s(n,W):
    return sum(W[j] for j in range(4) if (n>>j)&1)
def HG(n,W):
    H=Matrix(n,n,lambda i,j:s(i+j,W))
    G=Matrix(n,n,lambda i,j:(s(i+j+1,W)-s(i+j,W)) if j<n-1 else 1)
    return H.det(),G.det()
for n in (2,3,4):
    k=(n-1).bit_length()-1
    h,g=HG(n,w); u=w[k+1]-2*w[k]; sg=(-1)**n
    if n<=3*2**(k-1) and n>2**k:
        m=2**(k+1)-n+1; h2,g2=HG(m,w); e=2*n-2**(k+1)-1
        ph=sg*u**(e-1)*(-u*h2+sg*w[k]**2*g2); pg=sg*u**e*g2
    else:
        m=n-2**k; W=list(w); W[k]=w[k+1]/2; W[k+1]=0
        h2,g2=HG(m,W); c=Rational(2)**(2*n-3*2**k-1)
        ph=c*u**(2**k-1)*(u*h2+sg*w[k]**2*g2); pg=c*u**(2**k)*g2
    print(n,'h/pred =',simplify(h/ph),' g/pred =',simplify(g/pg))
