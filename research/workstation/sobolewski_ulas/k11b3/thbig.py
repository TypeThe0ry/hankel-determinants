import flint,sys
B=int(sys.argv[1]); N=int(sys.argv[2]); ks=[int(a) for a in sys.argv[3].split(',')]
def s(m):
    t=0
    while m: t+=m%B; m//=B
    return t
for k in ks:
    mn=None;nz=0
    for n in range(1,N):
        A=[[s(i+j+k) for j in range(n)] for i in range(n)]
        h=flint.fmpz_mat(A).det(); T=flint.fmpz_mat([[v+1 for v in r] for r in A]).det()-h
        if T!=0:
            nz+=1; th=flint.fmpq(h,T)
            if mn is None or th<mn: mn=th
    print(B,k,float(mn),nz,flush=True)
