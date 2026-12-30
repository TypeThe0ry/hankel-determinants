# Referee check for Section "Other values of t": B_c - 1 vs G_{alpha,beta}; A_d non-periodicity.
from fractions import Fraction as F
from itertools import groupby
N=1<<18
def comp(m): return tuple(len(list(g)) for _,g in groupby(bin(m)[2:]))
def word(c):
    s='';b='1'
    for x in c: s+=b*x; b='0' if b=='1' else '1'
    return s
def Bc1(c):  # B_c - 1 from definition
    r=len(c); out=set()
    for m in range(1,N):
        cm=comp(m)
        if len(cm)%r==0 and cm==c*(len(cm)//r): out.add(m)
    return out
def G_desc(c):
    w=word(c); wb=w.translate(str.maketrans('01','10'))
    u = w if len(c)%2==0 else w+wb; L=len(u); U=int(u,2)
    a=F(U,2**L-1); sets=[(a,-a)]; extra=set()
    if len(c)%2==1:
        lw=len(w); sets.append((a*2**lw, int(w,2)-a*2**lw)); extra.add(int(w,2))  # m=0 term
    out=set(extra)
    for al,be in sets:
        m=1
        while True:
            v=al*2**(L*m)+be; assert v.denominator==1
            if v>=N: break
            out.add(int(v)); m+=1
    return out,sets
for c in [(1,),(2,),(1,2),(2,1),(3,),(1,3),(1,2,1),(1,1,2),(2,2),(1,1)]:
    A=Bc1(c); B,s=G_desc(c)
    print(c, word(c), sorted(A)[:6], 'match' if A==B else 'MISMATCH', [(str(x),str(y)) for x,y in s])
# A_d: Schubr Sec 5.1
def zdl(d,l):
    k,r=divmod(l,d)
    if r==0: k,r=k-1,d
    return F(2**r*(2**(k*d)-1),2**d-1)-(2 if r<d else 1)
def inA(d,n):
    l=d+1
    while 2**l <= 4*n+8:
        z=zdl(d,l)
        s=(n+z+1)//2**l  # candidate s near n/2^l
        for ss in (s-1,s,s+1):
            if ss>=1 and ss%2==1 and 2**l*ss-z-1 < n <= 2**l*ss+z+1: return True
        l+=1
    return False
for d in range(2,7):
    alt=[int('10'*k,2)+1 for k in range(2,12)]  # n with n-1 = (10)^k
    print('d',d,'alt (10)^k members?',[inA(d,n) for n in alt])
    M=1<<14; comp_=[n for n in range(2,M) if not inA(d,n)]
    print('   complement count <2^14:',len(comp_),' <2^13:',sum(1 for n in comp_ if n<1<<13))
