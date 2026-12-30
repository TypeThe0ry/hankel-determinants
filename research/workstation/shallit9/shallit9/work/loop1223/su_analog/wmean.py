import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from flint import fmpz_mat
a=seq(3000); bad=0; tot=0
for n in range(2,14):
    for k in range(0,150):
        H,S=HS(a,n,k)
        # cofactors of the matrix [row0 = a_{k+j}; rows i>=1 = Delta a_{k+i+j}]
        rows=[[a[k+i+j]-a[k+i+j-1] for j in range(n)] for i in range(1,n)]
        C=[]
        for j in range(n):
            m=fmpz_mat(n-1,n-1,[r[jj] for r in rows for jj in range(n) if jj!=j]) if n>1 else None
            C.append((-1)**j*m.det())
        H2=sum(a[k+j]*C[j] for j in range(n)); S2=sum(C)
        tot+=1
        if not(H2==H and S2==S): bad+=1
print('windows',tot,'mismatches',bad)
