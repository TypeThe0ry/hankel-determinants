from flint import fmpz_mat
def run(b,N):
    def nu(x):
        k=0
        while x%b==0: x//=b;k+=1
        return k
    out=[]
    for t in (0,1):
        for n in range(1,N):
            A=fmpz_mat(n,n,[1+nu(i+j+t+1) for i in range(n) for j in range(n)])
            if A.det()==0:
                B=fmpz_mat(n+1,n+1,[(A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
                if B.det()!=0: out.append((t,n,A.rank()))
    return out
for b,N in ((3,60),(4,60),(5,50),(6,45)): print(b,run(b,N))
