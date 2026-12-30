import sys
from flint import fmpz_mat
b=int(sys.argv[1]); KM=int(sys.argv[2]); NM=int(sys.argv[3])
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def G(l,m):
    r=m%(b**l); return b**(l-1)+2<=r<=b**l-b**(l-1)-1
def pred0(n,k):
    l=1
    while b**(l-1)<=n+k+2:
        if G(l,n) and G(l,n+k): return True
        l+=1
    return False
D={}
for k in range(0,KM+3):
    for n in range(0,NM+2):
        D[k,n]=int(fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det()) if n else 1
sg=lambda x:(x>0)-(x<0)
free=hard=bad=0; hardlist=[]
for k in range(0,KM+1):
    for n in range(2,NM+1):
        # target D[k+2,n-1], identity D[k,n-1]*D[k+2,n-1] = D[k,n]*D[k+2,n-2] + D[k+1,n-1]^2
        assert D[k,n-1]*D[k+2,n-1]==D[k,n]*D[k+2,n-2]+D[k+1,n-1]**2
        tgt=D[k+2,n-1]
        if (tgt==0)!=pred0(n-1,k+2) and n-1>=1 and not (n-1==1 and k+2==0): bad+=1
        if tgt==0: continue
        A=D[k,n]*D[k+2,n-2]; B=D[k+1,n-1]**2
        if D[k,n-1]!=0 and A>=0 and A+B>0: free+=1
        else: hard+=1; hardlist.append((n-1,k+2,sg(D[k,n-1]),sg(A),B>0))
print('b',b,'free',free,'hard',hard,'conj mismatches',bad)
print(hardlist[:60])
