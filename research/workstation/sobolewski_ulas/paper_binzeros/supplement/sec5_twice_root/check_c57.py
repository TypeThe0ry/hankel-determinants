"""Checks for the note on H(n, 2*zeta).  python check_c57.py"""
import re, flint, sys
def runs(N): return [len(m.group()) for m in re.finditer(r'0+|1+',bin(N)[2:])]   # from the top
def nonvan(n,d):
    r=runs(n-1)
    if all(x<d for x in r): return True
    big=[i for i,x in enumerate(r) if x>=d]
    return len(big)==1 and r[big[0]]==d and big[0]>=len(r)-2
def inA(n,d):   # Sobolewski-Ulas set A_d: n = 2^l s + i, s odd, l>=d+1, -z<=i<=z+1
    for l in range(d+1, n.bit_length()+2):
        k,r=divmod(l,d)
        if r==0: k,r=k-1,d
        z=(2**r*(2**(k*d)-1))//(2**d-1)-(2 if r<d else 1)
        for s in range(max(1,(n-z)//2**l-1),(n+z+1)//2**l+2):
            if s%2 and 2**l*s-z<=n<=2**l*s+z+1: return True
    return False
# 1. complement of A_d = described set
bad=sum(1 for d in range(2,8) for n in range(2,1<<15) if nonvan(n,d)==inA(n,d))
print('A_d vs run description, d=2..7, n<2^15: mismatches',bad)
# 2. determinants modulo primes p = 1 mod d, t = 2*zeta, zeta of order d in F_p
def s(v,t,p): return sum(pow(t,j,p) for j in range(v.bit_length()) if v>>j&1)%p
def order_d_elt(d,p):
    for g in range(2,p):
        z=pow(g,(p-1)//d,p)
        if all(pow(z,d//q,p)!=1 for q in range(2,d+1) if d%q==0): return z
dbad=0; NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 160
for d in range(2,9):
    for p in (1000003,1000033,1000081,1000099,1000117,1000133,1000151,1000159,1000171,1000183):
        if (p-1)%d==0: break
    t=2*order_d_elt(d,p)%p
    for n in range(2,NMAX):
        D=int(flint.nmod_mat(n,n,[s(i+j,t,p) for i in range(n) for j in range(n)],p).det())
        if (D!=0)!=nonvan(n,d): dbad+=1; print('det mismatch',d,n,D)
print('determinants mod p, d=2..8, n<%d: mismatches'%NMAX,dbad)
# 3. exact check over Q(zeta) for d=3, small n (Gaussian elimination via flint fmpq_poly mod Phi_3 is slow; use d=2 exactly)
eb=0
for n in range(2,60):
    D=flint.fmpz_mat(n,n,[sum((-2)**q for q in range((i+j).bit_length()) if (i+j)>>q&1) for i in range(n) for j in range(n)]).det()
    if (D!=0)!=nonvan(n,2): eb+=1
print('exact determinants t=-2, n<60: mismatches',eb)
# 4. counts of non-vanishing orders below 2^L versus rho^L
for d in (3,4,5):
    import numpy as np
    rho=max(abs(x) for x in np.roots([1]+[-1]*(d-1)))
    c=[sum(1 for n in range(2,2**L+1) if nonvan(n,d)) for L in (12,14,16)]
    print('d',d,'counts',c,'ratio/rho^L',[round(c[i]/rho**L,3) for i,L in enumerate((12,14,16))])
print('ALL OK' if bad==0 and dbad==0 and eb==0 else 'FAIL')
