import sys; sys.path.insert(0,'tools')
from seq import prefix
p=1000003
a=prefix(1<<14)
def inv(M):
    n=len(M); A=[r[:]+[int(i==j) for j in range(n)] for i,r in enumerate(M)]
    for c in range(n):
        pv=next((r for r in range(c,n) if A[r][c]%p),None)
        if pv is None: return None
        A[c],A[pv]=A[pv],A[c]; iv=pow(A[c][c],p-2,p); A[c]=[x*iv%p for x in A[c]]
        for r in range(n):
            if r!=c and A[r][c]:
                f=A[r][c]; A[r]=[(x-f*y)%p for x,y in zip(A[r],A[c])]
    return [r[n:] for r in A]
def mm(A,B): return [[sum(x*y for x,y in zip(r,c))%p for c in zip(*B)] for r in A]
def rank(M):
    M=[r[:] for r in M]; rk=0; n=len(M); m=len(M[0])
    for c in range(m):
        pv=next((r for r in range(rk,n) if M[r][c]%p),None)
        if pv is None: continue
        M[rk],M[pv]=M[pv],M[rk]; iv=pow(M[rk][c],p-2,p); M[rk]=[x*iv%p for x in M[rk]]
        for r in range(n):
            if r!=rk and M[r][c]: f=M[r][c]; M[r]=[(x-f*y)%p for x,y in zip(M[r],M[rk])]
        rk+=1
    return rk
for n in (6,8,12,16):
    res={}
    for k in range(0,400,7):
        U=[[a[2*(k+i+j)]%p for j in range(n)] for i in range(n)]
        V=[[a[2*(k+i+j)+1]%p for j in range(n)] for i in range(n)]
        U1=[[a[2*(k+1+i+j)]%p for j in range(n)] for i in range(n)]
        Ui=inv(U)
        if Ui is None: continue
        VUV=mm(mm(V,Ui),V)
        S=[[(U1[i][j]-VUV[i][j])%p for j in range(n)] for i in range(n)]
        D=[[(S[i+1][j]-S[i][j+1])%p for j in range(n-1)] for i in range(n-1)]
        r=rank(D); res[r]=res.get(r,0)+1
    print("n=%d Hankel-defect rank distribution (max possible %d):"%(n,n-1),dict(sorted(res.items())))
