"""Exact checks for Subsection 'The base 4' of Section 9 (shift by five, b=4).
(M) Lemma mult54: Q_N entries at N=4q; (G) eq. (gambig) -varpi > kappa^2 phibar_N when 4|q;
(N) Lemma neigh54: formula for mbar_{N+-1} and its sign (positive iff varpi<0);
(H) Lemma hard54: decomposition at N=4q+2, m^0>0, chibar_M<0, L>=3, a>3lambda/4;
(X) Prop chihat54: chihat_n<0 at n=4q-3 (q>=3) and n=4(q+1)+1, with -chibar_{n'+1} > 7/4 a^2 > varpi;
(T) Theorem fivefour: vanishing pattern and the sign rule modulo 16 for n<230.
Requires python-flint."""
from flint import fmpq_mat
b=4; c=3
s=lambda m: (m%b)+s(m//b) if m else 0
def w(m):
    k=1
    while m%b==0: m//=b;k+=1
    return k
def inD(n):
    if n<0: return False
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
def Q(N):
    G=fmpq_mat(N,N,[s(i+j+1) for i in range(N) for j in range(N)]).inv()
    r=[sum(G[i,j] for j in range(N)) for i in range(N)]
    return sum(r),r[0],r[1],G[0,0],G[0,1],G[1,1]
def Wd(q):
    W=fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)]).inv()
    return sum(W[0,j] for j in range(q))/c, W[0,0]/c
def akern(q):
    if q==0: return 1
    M=fmpq_mat(q+1,q+1,[w(i+j+1) if j<q else 1 for i in range(q+1) for j in range(q+1)])
    return M.transpose().solve(fmpq_mat(q+1,1,[0]*q+[1]))[0,0]
cnt=0
for q in range(1,70):
    if not(inD(q) or inD(q-1)): continue
    N=b*q
    if N+1>260: break
    k,g=Wd(q); phi,ps,pp,x,y,z=Q(N)
    assert x==y==k*k*phi and z==k*k*phi+g and x*z-y*y==k*k*phi*g
    for M in (N-1,N+1):
        if M==3: continue
        P,ps,pp,x,y,z=Q(M); D=P-phi; lam=k*P-ps; m=x*z-y*y
        F=k*k*P*g+k*k*(P-D)*lam**2/D-2*g*k*lam+g*lam**2/D
        assert m==F and (m>0)==(g<0) and m!=0, (q,M)
        if g<0: assert -g>k*k*phi
        cnt+=1
for q in range(1,70):
    if not inD(q): continue
    N=b*q+2
    if N>260: break
    qs = q if q%4==0 else q+1
    M = b*q+1 if q%4==0 else b*q+3
    k,g=Wd(qs); assert g<0
    phip=Q(b*qs)[0]; P,ps,pp,x,y,z=Q(M); fN,pN,ppN,X,Y,Z=Q(N); a=akern(q)
    assert fN==0 and pN==-a and ppN==a
    lam=k*P-ps; d=phip-P; L=lam/(k*P)
    m0=a*k*k/d*(a*L*L*P+4*a*d*(L-1)-2*k*L*L*P*(P+d))
    D2=-a-ps
    assert X*Z-Y*Y==m0+g*(x-D2**2/P) and m0>0 and x<0 and L>=3 and a>lam*3/4
    cnt+=1
print("(M),(G),(N),(H) passed:",cnt)
from flint import fmpz_mat
detk=lambda k,n: int(fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det()) if n else 1
def chibar(n):
    P,ps,pp,x,y,z=Q(n); return x
cx=0
for q in range(1,70):
    if not inD(q): continue
    for n,qs in ((4*q-3,q),(4*(q+1)+1,q+1)):
        if n==4*q-3 and q<3: continue
        if n>260: continue
        chihat=fmpq_mat(1,1,[detk(5,n-1)]) [0,0]/detk(3,n)
        assert chihat<0,(q,n)
        k,g=Wd(qs)
        if qs%4:
            p=(qs-1)//4 if qs%4==1 else (qs-3)//4
            a=akern(p); npl=4*q-1 if n==4*q-3 else 4*(q+1)+1
            mc=-chibar(npl)
            assert mc>fmpq_mat(1,1,[7])[0,0]/4*a*a>g,(q,n)
        cx+=1
print("(X) passed:",cx)
ct=0
for n in range(1,230):
    d=detk(5,n)
    assert (d==0)==(not any(inD(e) for e in range(n-2,n+6))),n
    if n>=2 and any(inD(e) for e in range(n,n+4)):
        same=(d>0)==(detk(1,n+2)>0)
        assert same==(n%4==0 or n%16 in (2,10,13,15)),n
    ct+=1
print("(T) passed:",ct)
print("all checks passed")
