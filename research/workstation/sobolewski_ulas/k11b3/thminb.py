import flint,sys
B=int(sys.argv[3])
def s3(m):
    t=0
    while m: t+=m%B; m//=B
    return t
N=int(sys.argv[1]); M=int(sys.argv[2])
for k in range(0,M+1):
    mn=None; arg=None; neg=[]
    for n in range(1,N):
        H=flint.fmpz_mat([[s3(i+j+k) for j in range(n)] for i in range(n)])
        h=H.det()
        H1=flint.fmpz_mat([[s3(i+j+k)+1 for j in range(n)] for i in range(n)])
        T=H1.det()-h
        if T!=0:
            th=flint.fmpq(h,T)
            if mn is None or th<mn: mn,arg=th,n
            if th<=0: neg.append(n)
    print(k, float(mn), arg, neg[:10], flush=True)
