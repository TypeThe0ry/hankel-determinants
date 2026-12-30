from h import *
from flint import fmpz_poly
a=seq(70000)
ok=0;tot=0
for n in (1,2,3,4,8,16,32,64,128):
    ks=[k for k in range(0,3000) if a[k:k+n-1]==a[k+n:k+2*n-1]]
    seen=set()
    for k in ks:
        u=tuple(a[k:k+n])
        if u in seen: continue
        seen.add(u)
        H,S=HS(a,n,k); H=int(H);S=int(S)
        U=fmpz_poly(list(u)); R=int(U.resultant(fmpz_poly([-1]+[0]*(n-1)+[1])))  # prod U(zeta) up to sign
        s1=sum(u)
        tot+=1
        good = abs(H)==abs(R) and (R==0 or abs(S)*s1==abs(H)*n)
        ok+=good
        # block criterion for n power of 2
        if n&(n-1)==0 and n>1:
            nz=True
            m=1
            while 2**m<=n:
                b=2**(m-1); v=[0]*b
                for i in range(n//b):
                    for s in range(b): v[s]+=(-1)**i*u[i*b+s]
                nz&=any(v); m+=1
            assert nz==(H!=0)
    print(n,len(seen),'distinct periodic windows')
print(ok,tot)
