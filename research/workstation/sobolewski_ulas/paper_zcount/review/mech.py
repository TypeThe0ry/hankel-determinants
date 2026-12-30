import sys, random, math, itertools; sys.path.insert(0,'.')
from qz import *
from sympy import factorint, isprime, totient
random.seed(7)
# (i) U_depth == U_comp (eq. runs), and swap identity, exactly
def comp_of(m):
    M=m.bit_length(); b=[(m>>i)&1 for i in range(M)]; c=[]; r=1
    for i in range(1,M):
        if b[i]==b[i-1]: r+=1
        else: c.append(r); r=1
    c.append(r); return c   # bottom first
for d in (2,3,4,6):
    z=zeta(d)
    for _ in range(150):
        m=random.randrange(1,1<<14)
        assert (U_depth(m,z)-U_comp(comp_of(m),z)).iszero()
    for _ in range(150):
        r=random.randint(2,9); pre=[random.randint(1,4) for _ in range(random.randint(0,4))]; post=[random.randint(1,4) for _ in range(random.randint(0,3))]
        q=sum(pre)
        diff=U_comp(pre+[r,1]+post,z)-U_comp(pre+[1,r]+post,z)
        assert (diff+z**q*a_r(r,z)).iszero()
print('eq.(runs) and Lemma swap verified exactly (random tests, d=2,3,4,6)')
# (ii) concatenation identity
for d in (2,3,4,6):
    z=zeta(d)
    for _ in range(100):
        c1=[random.randint(1,4) for _ in range(random.randint(1,4))]; c2=[random.randint(1,4) for _ in range(random.randint(1,4))]
        assert (U_comp(c1+c2,z)-U_comp(c1,z)-z**sum(c1)*U_comp(c2,z)).iszero()
print('concatenation identity verified')
# (iii) Lemma prim for zeta=-1 (alpha=-2): primitive part of 2^r+1 vs bound (2^r-1)/(3r); and that the
#      denominator of a_r is divisible by I_r
from fractions import Fraction
def ordmod(a,p):
    a%=p; k=1; x=a
    while x!=1: x=x*a%p; k+=1
    return k
z=zeta(2)
for r in [3,5,7,11,13,17,19,23]:
    N=2**r+1; prim=1
    for p,e in factorint(N).items():
        if p!=2 and ordmod(-2,p)==r: prim*=p**e
    den=a_r(r,z).a.denominator
    print(f'd=2 r={r}: I_r={prim}, bound={(2**r-1)/(3*r):.2f}, I_r>=bound {prim>=(2**r-1)/(3*r)}, I_r | den(a_r) {den%prim==0}')
# (iv) Lemma indep brute force: d=2, primes 5,7,11 (B=(31)/15 -> |u|<=2); d=3 primes 11,13,17 (B=2047/33=62.03)
def brute(d,rs):
    z=zeta(d); A=[a_r(r,z) for r in rs]
    r1=rs[0]; B=(2**r1-1)/(3*r1); U=math.ceil(B)-1
    # scale to integer vectors
    den=1
    for x in A: den=math.lcm(den,x.a.denominator,x.b.denominator)
    vec=[(int(x.a*den),int(x.b*den)) for x in A]
    # meet in the middle on last coordinate: enumerate u1,u2, store; then u3
    from collections import defaultdict
    tab=defaultdict(list)
    for u1 in range(-U,U+1):
        for u2 in range(-U,U+1):
            tab[(u1*vec[0][0]+u2*vec[1][0], u1*vec[0][1]+u2*vec[1][1])].append((u1,u2))
    sols=[]
    for u3 in range(-U,U+1):
        key=(-u3*vec[2][0],-u3*vec[2][1])
        for (u1,u2) in tab.get(key,[]):
            if (u1,u2,u3)!=(0,0,0): sols.append((u1,u2,u3))
    return U,sols
for d,rs in [(2,[5,7,11]),(2,[7,11,13]),(3,[11,13,17])]:
    ph=int(totient(d))
    assert rs[0]>d**ph
    U,s=brute(d,rs); print(f'Lemma indep brute force d={d} r={rs} |u_i|<={U}: nontrivial solutions {len(s)}')
