from flint import fmpz_mat
for b in (3,4,5,6):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def inD(n):
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    D=[n for n in range(0,80) if inD(n)]
    det=lambda n,k: fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det() if n>0 else 1
    bad=0;cnt=0
    for d,e in zip(D,D[1:]):
        if e>62: break
        for k in range(0,25):
            for n in range(d+3,e-k): cnt+=1; bad+= det(n,k)!=0
            if e-d>=k+2: cnt+=2; bad+= (det(d+2,k)==0)+(det(e-k,k)==0)
    print(b,'cases',cnt,'failures',bad)
