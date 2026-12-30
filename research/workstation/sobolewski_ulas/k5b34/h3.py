from flint import fmpq_mat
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
    def Q(k,N):
        G=fmpq_mat(N,N,[s(i+j+k) for i in range(N) for j in range(N)]).inv()
        r=[sum(G[i,j] for j in range(N)) for i in range(N)]
        return sum(r),r[0],G[0,0]
    for q in range(0,60):
        if not inD(q): continue
        for (n,n1,qq,lab) in ((b*q-3,b*q-2,q,'i'),(b*(q+1)+1,b*(q+1),q+1,'ii')):
            if n<1 or n1>200 or qq<1: continue
            W=fmpq_mat(qq,qq,[w(i+j+1) for i in range(qq) for j in range(qq)]).inv()
            g=W[0,0]/c
            f,p,x=Q(3,n); f1,p1,x1=Q(3,n1)
            print(b,lab,'q=%d n=%d'%(q,n),'gamma=%.4g'%float(g),'phihat=%s psihat=%.4g chihat=%.4g'%(f,float(p),float(x)),'phihat1=%.4g'%float(f1),'psi^2/phi1=%.4g'%float(p*p/f1))
