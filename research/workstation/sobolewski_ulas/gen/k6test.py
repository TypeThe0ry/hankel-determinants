from flint import fmpz_mat
for b in (5,6,7):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    for k in (5,6,7,8):
        zs=[]
        for n in range(1,70):
            # inside the window e-k<=n<=e+2 only
            es=[e for e in range(n-2,n+k+1) if inD(e)]
            if not es: continue
            d=fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det()
            if d==0: zs.append((n,[n-e for e in es]))
        print('b=%d k=%d zeros inside windows (n, n-e):'%(b,k),zs)
