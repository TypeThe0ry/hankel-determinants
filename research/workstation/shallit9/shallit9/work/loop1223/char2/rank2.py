# rank over F_2(y) of degree-e monomials in D,E,F (level b) in F_2(y)[x]/(x^b-y), via y -> alpha in GF(2^m)
import sys, itertools
M=31; MOD=(1<<31)|(1<<3)|1   # x^31+x^3+1 irreducible over F_2
def gmul(a,b):
    r=0
    while b:
        if b&1: r^=a
        b>>=1; a<<=1
        if a>>M: a^=MOD
    return r
def ginv(a):
    # a^(2^M-2)
    r=1; e=(1<<M)-2
    while e:
        if e&1: r=gmul(r,a)
        a=gmul(a,a); e>>=1
    return r
def sig(w):
    m={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}; return [c for y in w for c in m[y]]
def pm(f,g):  # F_2 polys as int bitmasks
    r=0
    while g:
        if g&1: r^=f
        g>>=1; f<<=1
    return r
def run(b,e,alpha):
    j=b.bit_length()-1; t={i:[i] for i in (1,2,3,4)}
    for _ in range(j): t={i:sig(t[i]) for i in t}
    def poly(i): # first letter at x^{b-1}, coefficients mod 2
        v=0
        for m,c in enumerate(t[i]): 
            if c&1: v|=1<<(b-1-m)
        return v
    # D=g2-g1 etc mod 2: coefficient = (tile2[m]-tile1[m]) mod 2
    def diff(i):
        v=0
        for m in range(b):
            if (t[i][m]-t[1][m])&1: v|=1<<(b-1-m)
        return v
    D,E,F=diff(2),diff(3),diff(4)
    apow=[1]
    for _ in range(e+2): apow.append(gmul(apow[-1],alpha))
    rows=[]
    for ex in itertools.product(range(e+1),repeat=3):
        if sum(ex)!=e: continue
        f=1
        for g,c in zip((D,E,F),ex):
            for _ in range(c): f=pm(f,g)
        row=[0]*b; i=0
        while f:
            if f&1: row[i%b]^=apow[i//b]
            f>>=1; i+=1
        rows.append(row)
    L=len(rows); rank=0
    for c in range(b):
        piv=next((r for r in range(rank,L) if rows[r][c]),None)
        if piv is None: continue
        rows[rank],rows[piv]=rows[piv],rows[rank]
        iv=ginv(rows[rank][c]); rows[rank]=[gmul(x,iv) for x in rows[rank]]
        for r in range(L):
            if r!=rank and rows[r][c]:
                f=rows[r][c]; rr=rows[rank]; rows[r]=[x^gmul(f,y) for x,y in zip(rows[r],rr)]
        rank+=1
        if rank==L: break
    return L,rank
for b,e in ((8,2),(16,4),(32,6),(64,9),(128,14)):
    print(b,e,run(b,e,0x1234567),flush=True)
