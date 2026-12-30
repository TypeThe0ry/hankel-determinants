from flint import fmpq_mat
import sys
for b in (4,3):
    c=b-1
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
    for q in range(1,60):
        if not(inD(q) or inD(q-1)): continue
        N=b*q
        if N+1>200: break
        W=fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)]).inv()
        al=sum(W[0,j] for j in range(q)); k=al/c; g=W[0,0]/c
        phi=Q(N)[0]
        for M in (N-1,N+1):
            P,ps,pp,x,y,z=Q(M); D=P-phi; lam=k*P-ps
            m=x*z-y*y
            t1=k*k*P*g; t2=k*k*(P-D)*lam**2/D if D else None; t3=-2*g*k*lam; t4=g*lam**2/D if D else None
            print(b,'q=%d M=%d'%(q,M),'case','A' if inD(N) else 'B','P=0' if P==0 else 'P>0','g%s'%('+' if g>0 else '-'),'m=%.4g'%float(m),'terms',['%.4g'%float(v) for v in (t1,t2,t3,t4)] if D else 'D=0')
    sys.stdout.flush()
