"""Exact check of Theorem 1 of the note: for 2 <= n <= NMAX,
det[s(i+j)]_{0<=i,j<n} = 0, where s(m) = sum_j (-1)^j eps_j(m) is the alternating binary digit sum,
if and only if the run sum S(n) = sum_k (-1)^k g(r_k) vanishes, g(r) = 1/((-1/2)^r - 1),
r_k = position of bit k of n-1 inside its run, counted from the top of the run.
Also checks the run-by-run form (contribution (-1)^p * G_L of a run of length L with lowest position p)
and the family N(a,b) of Section 3. Requires python-flint."""
import sys
from fractions import Fraction as F
from flint import fmpz_mat
NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 600
def s(m):
    t=0;j=0
    while m:
        if m&1: t+=(-1)**j
        m>>=1;j+=1
    return t
g=lambda r: 1/(F(-1,2)**r-1)
def bits(N):
    return [(N>>k)&1 for k in range(N.bit_length())]
def rk(N):
    b=bits(N);K=len(b)-1;r=[0]*(K+1)
    for k in range(K,-1,-1):
        r[k]=1 if k==K or b[k+1]!=b[k] else r[k+1]+1
    return r
def S(n):
    return sum((-1)**k*g(r) for k,r in enumerate(rk(n-1)))
def runs(N):
    b=bits(N);out=[];p=0
    while p<len(b):
        L=1
        while p+L<len(b) and b[p+L]==b[p]: L+=1
        out.append((p,L));p+=L
    return out
G=lambda L: sum((-1)**j*g(L-j) for j in range(L))
zeros=[]
for n in range(2,NMAX+1):
    d=fmpz_mat(n,n,[s(i+j) for i in range(n) for j in range(n)]).det()
    Sn=S(n)
    assert (d==0)==(Sn==0),n
    assert Sn==sum((-1)**p*G(L) for p,L in runs(n-1)),n
    if d==0: zeros.append(n)
print("Theorem 1 confirmed for 2<=n<=%d; zeros:"%NMAX, zeros)
def Nab(a,b):
    # runs from the least significant bit: a runs of length 2, one of length 1, b of length 2; top run of ones
    L=[2]*a+[1]+[2]*b
    bitsl=[];cur=1 if len(L)%2==1 else 0  # top run is ones: choose parity so that the last run is 1
    for x in L:
        bitsl+= [cur]*x; cur^=1
    assert bitsl[-1]==1
    return sum(v<<k for k,v in enumerate(bitsl))
for a in range(0,13):
    for b in range(0,15):
        N=Nab(a,b)
        assert [l for p,l in runs(N)]==[2]*a+[1]+[2]*b
        assert S(N+1)==F(-2,3)*(a+1-b),(a,b)
        assert (S(N+1)==0)==(b==a+1),(a,b)
print("family N(a,b): S=0 iff b=a+1 for a<=12, b<=14")
print("all checks passed")
