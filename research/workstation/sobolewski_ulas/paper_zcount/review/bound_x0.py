# (1) rigor bound for cnt.c: log2(L*D), D=lcm_{lam<=L}(2^lam-(-1)^lam), and product of the 8 primes used
# (2) recompute i_M and x0 from c34.txt independently (exact rational bisection + mpmath)
import math, sys
from fractions import Fraction
from mpmath import mp, mpf, findroot, log
L=34; D=1
for lam in range(1,L+1): D=math.lcm(D, 2**lam-(-1)**lam)
print('log2(L*D) =', math.log2(L)+math.log2(D))
def isprime(n):
    if n<2: return False
    for p in [2,3,5,7,11,13,17,19,23,29,31,37]:
        if n%p==0: return n==p
    d=n-1;s=0
    while d%2==0: d//=2;s+=1
    for a in [2,3,5,7,11,13,17,19,23,29,31,37,41]:
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
P=[];c=(1<<61)-1
while len(P)<8:
    if isprime(c): P.append(c)
    c-=2
prod=math.prod(P); print('primes',P[0],P[-1],' log2(prod)=',math.log2(prod), ' prod > 2*L*D:', prod>2*L*D)
# x0
z={0:1}
for line in open(sys.argv[1]):
    M,cM,acc=map(int,line.split()); z[M]=cM
Lm=max(z); i={}
for M in range(1,Lm+1):
    i[M]=z[M]-sum(i[j]*z[M-j] for j in range(1,M))
print('i_M:', [i[M] for M in range(1,Lm+1)])
print('negative:', [M for M in i if i[M]<0], ' gcd support:', math.gcd(*[M for M in i if i[M]>0]))
# check cumulative column
acc=0
for M in range(1,Lm+1): acc+=z[M]
print('total zeros n<=2^%d:'%Lm, acc)
mp.dps=40
f=lambda x: sum(i[M]*x**M for M in i)-1
lo,hi=Fraction(0),Fraction(1)
assert f(lo)<0<f(hi)
for _ in range(80):
    mid=(lo+hi)/2
    if f(mid)>0: hi=mid
    else: lo=mid
x0=mpf(hi.numerator)/hi.denominator
print('x0 =', mp.nstr(x0,15), ' -log2 x0 =', mp.nstr(-log(x0)/log(2),15))
# sanity: z_M 2^-M M^2 range for 20..34
r=[z[M]*M*M/2**M for M in range(20,Lm+1)]
print('z_M M^2/2^M for 20..34: min %.4f max %.4f'%(min(r),max(r)))
# coefficients of 1/(1-I_34) vs z_M and ratio to x0^-M
c=[1]+[0]*200
for n in range(1,201): c[n]=sum(i[M]*c[n-M] for M in i if M<=n)
print('lower-bound coeffs ratio c_n x0^n at n=100,150,200:', [mp.nstr(c[n]*x0**n,8) for n in (100,150,200)])
print('c_n <= z_n for n<=34:', all(c[n]<=z[n] for n in range(1,Lm+1)), ' equal:', all(c[n]==z[n] for n in range(1,Lm+1)))
