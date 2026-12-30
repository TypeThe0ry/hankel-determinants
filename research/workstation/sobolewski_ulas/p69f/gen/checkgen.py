# check: for all b,a, det H_n = 0 whenever m=n-1 has leading digit in [1,a-2] or a digit in [a+2,b-a-3] u [b-a+1,a-2]
import flint,sys
B,N=int(sys.argv[1]),int(sys.argv[2])
tot=0;bad=0;dens=[]
for b in range(2,B+1):
    for a in range(1,b):
        def c(m):
            t=0
            while m: t+=(m%b==a); m//=b
            return t
        cs=[c(s) for s in range(2*N)]
        mid=set(range(a+2,b-a-2))|set(range(b-a+1,a-1))
        def pred(m):
            if m==0: return True
            ds=[]
            while m: ds.append(m%b); m//=b
            return (1<=ds[-1]<=a-2) or any(d in mid for d in ds)
        npred=0
        for n in range(1,N+1):
            if not pred(n-1): continue
            npred+=1; tot+=1
            M=flint.nmod_mat(n,n,[cs[i+j] for i in range(n) for j in range(n)],1000000007)
            if M.det()!=0: bad+=1; print('FAIL',b,a,n)
        dens.append((b,a,npred))
print('checked',tot,'bad',bad)
print(dens)
