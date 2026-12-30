def inD(x):
    if x<0: return False
    while x:
        if x%3 not in (0,2): return False
        x//=3
    return True
D3nz=lambda m: any(inD(e) for e in range(m-1,m+4))
bad=[]
for n in range(1,200000):
    if not any(inD(e) for e in range(n-2,n+11)): continue
    q,rho=divmod(n,3)
    m=q+1 if rho==2 else q
    if not D3nz(m): bad.append((n,rho))
print(bad[:20],len(bad))
