# 2-adic elementary divisors of the template matrix over Z[y]_(2), via y -> alpha in Galois ring GR(2^K, m)
import sys, itertools
from flint import fmpz_poly
K=64; MODK=1<<K; m=7; F=[1,1,0,0,0,0,0,1]  # x^7+x+1 irreducible over F_2 (coeffs low->high)
def gmul(a,b):
    r=[0]*(2*m-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    for d in range(2*m-2,m-1,-1):
        c=r[d]
        if c:
            r[d]=0
            for k in range(m): r[d-m+k]-=c*F[k]
    return [x%MODK for x in r[:m]]
def gsub(a,b): return [(x-y)%MODK for x,y in zip(a,b)]
def v2(a):
    v=K
    for x in a:
        if x:
            t=(x&-x).bit_length()-1
            if t<v: v=t
    return v
def ginv_mod2(a):
    # inverse in GF(2^m): brute power a^(2^m-2) with arithmetic mod 2
    def m2(u,w):
        r=gmul(u,w); return [x&1 for x in r]
    r=[1]+[0]*(m-1); e=(1<<m)-2; base=[x&1 for x in a]
    while e:
        if e&1: r=m2(r,base)
        base=m2(base,base); e>>=1
    return r
def ginv(a):
    x=ginv_mod2(a); two=[2]+[0]*(m-1)
    for _ in range(7): x=gmul(x,gsub(two,gmul(a,x)))
    return x
def shift_down(a,s): return [x>>s for x in a]   # exact division by 2^s (a divisible)
def tri(j):
    X=fmpz_poly([0,1]); v=[fmpz_poly([1]),fmpz_poly([2]),fmpz_poly([3])]
    for i in range(j):
        y=X**(2**i); v=[(y-1)*v[0]+v[1], v[2]-v[0], y*v[1]]
    return v
alpha=[1,0,1,1,0,0,0]
def apow_list(n):
    out=[[1]+[0]*(m-1)]
    for _ in range(n): out.append(gmul(out[-1],alpha))
    return out
def smith(j,e):
    b=2**j; D,E,Fp=tri(j); AP=apow_list(e+2)
    rows=[]
    for ex in itertools.product(range(e+1),repeat=3):
        if sum(ex)!=e: continue
        f=D**ex[0]*E**ex[1]*Fp**ex[2]; c=[int(t) for t in f.coeffs()]
        row=[[0]*m for _ in range(b)]
        for i,t in enumerate(c):
            if t:
                q=AP[i//b]; r=row[i%b]
                for k in range(m): r[k]=(r[k]+t*q[k])%MODK
        rows.append(row)
    Mx=rows; L=len(Mx); vals=[]
    active_r=list(range(L)); active_c=list(range(b))
    while active_r and active_c:
        best=None
        for i in active_r:
            for jj in active_c:
                v=v2(Mx[i][jj])
                if v<K and (best is None or v<best[0]): best=(v,i,jj)
                if best and best[0]==0: break
            if best and best[0]==0: break
        if best is None: break
        s,pi,pj=best; vals.append(s)
        u=ginv(shift_down(Mx[pi][pj],s))  # unit part inverse
        for i in active_r:
            if i==pi: continue
            ent=Mx[i][pj]
            if v2(ent)>=K: continue
            f=gmul(shift_down(ent,s),u)   # ent = f*pivot
            ri=Mx[i]; rp=Mx[pi]
            for jj in active_c: ri[jj]=gsub(ri[jj],gmul(f,rp[jj]))
        active_r.remove(pi); active_c.remove(pj)
    from collections import Counter
    return L,len(vals),sorted(Counter(vals).items())
for j,es in ((7,(10,12,15)),):
    for e in es:
        print(j,2**j,e,smith(j,e),flush=True)
