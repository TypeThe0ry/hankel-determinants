from flint import fmpq_mat
b=3;c=2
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
for q in range(1,70):
    if not(inD(q) or inD(q-1)): continue
    N=3*q
    if N+1>215: break
    W=fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)]).inv()
    k=sum(W[0,j] for j in range(q))/c; g=W[0,0]/c
    phi=Q(N)[0]
    for M in (N-1,N+1):
        if M<3: continue
        P,ps,pp,x,y,z=Q(M); d=phi-P; lam=k*P-ps; m=x*z-y*y
        if d==0: print(q,M,'d=0',m); continue
        F=(-k*k*lam**2*(P+d)-d*g*g+g*(lam**2+4*d*k*lam-3*P*d*k*k))/d
        assert F==m,(q,M)
        f=lambda v:'%.3g'%float(v)
        print('q=%d M=%d %s g=%s m=%s | k2lam2phi=%s dg2=%s glam2=%s 4dgkl=%s | lam=%s k=%s P=%s d=%s'%(q,M,'P0' if P==0 else 'P+',f(g),f(m),f(k*k*lam**2*phi),f(d*g*g),f(g*lam**2),f(4*d*g*k*lam),f(lam),f(k),f(P),f(d)))
