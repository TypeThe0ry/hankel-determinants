# Independent exact count of zeros of U(n,-1) for n-1 of size M<=Mmax, straight from the depth definition
# (no V_r, no compositions): U*D = sum_i (-1)^i * D*gamma(lambda_i), integers.
import sys, math
Mmax=int(sys.argv[1])
D=1
for lam in range(1,Mmax+1): D=math.lcm(D,2**lam-(-1)**lam)
w=[0]+[ (2**(lam-1)*D)//((-1)**lam-2**lam) for lam in range(1,Mmax+1)]
for lam in range(1,Mmax+1): assert w[lam]*((-1)**lam-2**lam)==2**(lam-1)*D
acc=0
for M in range(1,Mmax+1):
    cnt=0
    for m in range(1<<(M-1),1<<M):
        b=[(m>>i)&1 for i in range(M)]
        # depths from the top: lambda_K=1, lambda_{i}=1 if b_i!=b_{i+1} else lambda_{i+1}+1
        lam=[0]*M; lam[M-1]=1
        for i in range(M-2,-1,-1): lam[i]=1 if b[i]!=b[i+1] else lam[i+1]+1
        s=0
        for i in range(M):
            s+= w[lam[i]] if i%2==0 else -w[lam[i]]
        if s==0: cnt+=1
    acc+=cnt
    print(M,cnt,acc,flush=True)
