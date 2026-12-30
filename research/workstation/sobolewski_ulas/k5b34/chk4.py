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
for q in range(1,60):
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
for q in range(1,60):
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
print('b=4 checks passed',cnt)
