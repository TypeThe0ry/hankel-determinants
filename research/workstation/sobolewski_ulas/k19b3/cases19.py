import sys
def inD(x):
    if x<0: return False
    while x:
        if x%3==1: return False
        x//=3
    return True
def win(m,a,b): return any(inD(e) for e in range(m+a,m+b+1))
Z=lambda u: inD(u) or inD(u+1) or inD(u+2)
def D6(n): return win(n,-1,6)
def G6(q): u,r=divmod(q,3); return r!=1 and Z(u)
def T7(m):
    u,r=divmod(m,3)
    if r==0: return u>=1 and win(u,-1,2) and (inD(u-1) or inD(u+2))
    return Z(u)
N=int(sys.argv[1]); pats={}; main=0
for q in range(1,N//3+2):
    need=[k for k in (19,20) if (win(3*q+1,-2,k) or (k==19 and win(3*q+2,-2,19)))]
    if not need: continue
    u,rp=divmod(q,3); p,pp=divmod(u,3)
    if rp==1:
        assert Z(u),q; continue
    if (pp==0 and inD(p) and p>=1) or (pp in (1,2) and (inD(p) or inD(p+1)) and u>=1): main+=1; continue
    key=(rp,pp,D6(q),D6(q+1),T7(q),T7(q+1),G6(q))
    hm=q+1 if not D6(q+1) else q
    pats.setdefault(key,[]).append((q, 'h7 window', win(hm,-2,7)))
print('main',main)
for k,v in pats.items(): print(k,len(v),v[:5], all(z[2] for z in v))
