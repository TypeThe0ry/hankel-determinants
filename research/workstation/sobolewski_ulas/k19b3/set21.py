def inD(x):
    if x<0: return False
    while x:
        if x%3==1: return False
        x//=3
    return True
def inG(m,l): return 3**(l-1)+2<=m%3**l<=3**l-3**(l-1)-1
def conj_zero(n,k): return any(inG(n,l) and inG(n+k,l) for l in range(1,14))
def win(m,a,b): return any(inD(e) for e in range(m+a,m+b+1))
def T3nz(v): return inD(v-1) or inD(v+2)
def set21(n):
    p,rho=divmod(n,3)
    if rho<2: return win(p,-1,7)
    q,vr=divmod(p,3)
    if vr<2: return inD(q) or inD(q+1) or inD(q+2)
    g3 = (q%3==0 or q%3==2) and (inD(q//3) or inD(q//3+1))
    return g3 and T3nz(q+1) and win(q+1,-1,2)
bad=[n for n in range(1,300000) if set21(n)==conj_zero(n,21)]
print(len(bad),bad[:20])
for k in (19,20):
    bad=[n for n in range(1,300000) if win(n,-2,k)==conj_zero(n,k)]
    print(k,len(bad),bad[:10])
