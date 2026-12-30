# Independent referee check for paper_c57 (not derived from supplement/check_c57.py)
import itertools, cmath, math, sys
import flint, sympy

def runlens(m):  # run lengths from the top
    w=bin(m)[2:]; return [len(list(g)) for _,g in itertools.groupby(w)]

def pred_nonzero(n,d):  # Theorem main (i)/(ii)
    R=runlens(n-1)
    longs=[i for i,L in enumerate(R) if L>=d]
    if not longs: return True
    if len(longs)!=1: return False
    i=longs[0]
    return R[i]==d and i>=len(R)-2

def z(d,l):
    q,r=divmod(l,d)
    if r==0: q,r=q-1,d
    return 2**r*(2**(q*d)-1)//(2**d-1)-(2 if r<d else 1)

def inAd_set(d,N):  # integers in A_d below N, built from SU's half-open intervals (2^l s - z - 1, 2^l s + z + 1]
    S=set(); l=d+1
    while 2**l - z(d,l) - 1 < N:
        zz=z(d,l); s=1
        while 2**l*s - zz - 1 < N:
            for n in range(2**l*s-zz, 2**l*s+zz+2):
                if 1<=n<N: S.add(n)
            s+=2
        l+=1
    return S

ok=True
# 1. A_d equality with run description
for d in range(2,9):
    N=2**16 if d<=5 else 2**15
    A=inAd_set(d,N)
    bad=[n for n in range(2,N) if (n in A)==pred_nonzero(n,d)]
    print("A_d vs (i)/(ii): d=%d n<%d mismatches=%d %s"%(d,N,len(bad),bad[:5])); ok&=not bad

def sdig(v,w):  # s_w(v)
    return sum(w[j] for j in range(v.bit_length()) if v>>j&1)

# 2. exact integer determinants at t=-2
NM=110
w=[(-2)**j for j in range(12)]
bad=[]
for n in range(2,NM):
    D=flint.fmpz_mat(n,n,[sdig(i+j,w) for i in range(n) for j in range(n)]).det()
    if (D!=0)!=pred_nonzero(n,2): bad.append(n)
print("exact t=-2, 2<=n<%d mismatches=%d %s"%(NM,len(bad),bad)); ok&=not bad
# d=2 list vs n_k-1,n_k,n_k+1 (n_k=ceil(2^{k+2}/3))
nk=set(); 
for k in range(0,20):
    a=-(-2**(k+2)//3); nk|={a-1,a,a+1}
bad=[n for n in range(2,2**18) if pred_nonzero(n,2)!=(n in nk)]
print("d=2 nonvanishing == {n_k-1,n_k,n_k+1}, n<2^18: mismatches=%d"%len(bad)); ok&=not bad
import re
pat=re.compile(r'^(10)*(1|11|110|100|1001)?$')
bad=[n for n in range(2,2**18) if pred_nonzero(n,2)!=(bool(pat.match(bin(n-1)[2:])) and bin(n-1)[2:]!='')]
print("d=2 explicit word list, n<2^18: mismatches=%d"%len(bad)); ok&=not bad

# 3. determinants mod primes, all elements of order d (all Galois conjugates)
def primes_1modd(d,start,k):
    out=[];p=start
    while len(out)<k:
        p=sympy.nextprime(p)
        if (p-1)%d==0: out.append(p)
    return out
for d,NMX in ((3,260),(4,260),(5,160),(7,120)):
    for p in primes_1modd(d,3*10**9+7,1):
        g=sympy.primitive_root(p)
        zs=[pow(g,(p-1)//d*a,p) for a in range(1,d) if math.gcd(a,d)==1]
        bad=[]; falsezero=0
        for zeta in zs:
            t=2*zeta%p
            for n in range(2,NMX):
                w=[pow(t,j,p) for j in range(n.bit_length()+1)]
                D=int(flint.nmod_mat(n,n,[sdig(i+j,w)%p for i in range(n) for j in range(n)],p).det())
                P=pred_nonzero(n,d)
                if P and D==0: falsezero+=1   # could be accidental p-divisibility; would need recheck
                if (not P) and D!=0: bad.append((zeta,n))
            
        print("mod p=%d d=%d, %d conjugates, n<%d: predicted-zero but nonzero=%d, predicted-nonzero but 0 mod p=%d"%(p,d,len(zs),NMX,len(bad),falsezero))
        ok&= (not bad) and falsezero==0

# 4. Proposition prop:run at t=2zeta: check u_k formula / E_k bookkeeping by recomputing the product-sum mod p for random n
def data(n):
    N=n-1;K=N.bit_length()-1;b=[N>>k&1 for k in range(K+1)]
    r=[0]*(K+1)
    for k in range(K,-1,-1):
        r[k]=1 if k==K or b[k+1]!=b[k] else r[k+1]+1
    nk=n;E=[0]*(K+1);typ=[0]*(K+1)
    for k in range(K,-1,-1):
        if k==0 or b[k-1]==b[k]:
            typ[k]='b';E[k]=2**k;nxt=nk-2**k
        else:
            typ[k]='a';E[k]=2*nk-2**(k+1)-1;nxt=2**(k+1)-nk+1
        nk=nxt
    return K,r,E,typ
p=2**61-1
import random
random.seed(7)
bad=0
for n in random.sample(range(2,700),80):
    K,r,E,typ=data(n)
    assert min(E)>=1
    w=[random.randrange(p) for _ in range(K+2)]
    inv=lambda x:pow(x,p-2,p)
    u=[(w[k+r[k]]-pow(2,r[k],p)*w[k])*inv(pow(2,r[k]-1,p))%p for k in range(K+1)]
    G=int(flint.nmod_mat(n,n,[ (sdig(i+j+1,w)-sdig(i+j,w))%p if j<n-1 else 1 for i in range(n) for j in range(n)],p).det())
    H=int(flint.nmod_mat(n,n,[sdig(i+j,w)%p for i in range(n) for j in range(n)],p).det())
    prodU=1
    for k in range(K+1): prodU=prodU*pow(u[k],E[k],p)%p
    S=sum(w[k]**2*inv(u[k]) for k in range(K+1))%p
    if prodU==0: continue
    c=G*inv(prodU)%p
    # H should equal (-1)^n * c * S
    if (H-(-1)**n*G*S)%p: bad+=1   # H = (-1)^n G sum w_k^2/u_k
    # |c| must be a power of two up to sign
    cc=c if c<p//2 else p-c
    if cc&(cc-1): bad+=1
print("prop:run H/G form and c=±2^a, 80 random n<700 mod 2^61-1: bad=%d"%bad); ok&=bad==0

# 5. archimedean step: top-term dominance with zeta=exp(2 pi i a/d), a != ±1
cnt=0;ex=None
for d in (5,7):
    for a in range(2,d-1):
        if math.gcd(a,d)!=1: continue
        zeta=cmath.exp(2j*math.pi*a/d)
        for n in range(2,2**14):
            R=runlens(n-1)
            if max(R)>=d: continue
            K,r,E,typ=data(n)
            terms=[(2*zeta)**k/(2*(zeta**r[k]-1)) for k in range(K+1)]
            top=abs(terms[K]); rest=sum(abs(x) for x in terms[:K])
            if top<=rest:
                cnt+=1
                if ex is None: ex=(d,a,n,bin(n-1)[2:],top,rest,abs(sum(terms)))
print("Z=empty, zeta non-principal: n with top <= sum of others:",cnt,"first",ex)
# paper's claimed bound for other summands uses 2 sin(pi/d); check actual top modulus vs claimed 2^{K-1}/(2 sin(pi/d))
print("ALL OK" if ok else "FAILURES")

# 6. Corollary: per-length counts F(l)+F(l-d)+sum_j F(l-d-j) vs brute force
def F(l,d):
    if l<0: return 0
    if l==0: return 1
    return sum(F(l-i,d) for i in range(1,d)) if d>2 else 1
for d in (2,3,4,5):
    bad=0
    for l in range(1,17):
        brute=sum(1 for m in range(2**(l-1),2**l) if pred_nonzero(m+1,d))
        formula=F(l,d)+F(l-d,d)+sum(F(l-d-j,d) for j in range(1,d))
        bad+=brute!=formula
    print("Cor count per length d=%d, l<=16: mismatches=%d"%(d,bad))
