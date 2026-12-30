from flint import fmpq_mat
for b in (3,4):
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
    for q in range(1,30):
        if not(inD(q) or inD(q-1)): continue
        N=b*q
        if N>130: break
        G=fmpq_mat(N,N,[s(i+j+1) for i in range(N) for j in range(N)]).inv()
        W=fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)]).inv()
        al=sum(W[0,j] for j in range(q)); be=W[0,0]; k=al/c
        phi=sum(G[i,j] for i in range(N) for j in range(N))
        print(b,q,'chi',G[0,0]-k*k*phi,'iota',G[0,1]-k*k*phi,'chip',G[1,1]-k*k*phi,'beta/c',be/c)
