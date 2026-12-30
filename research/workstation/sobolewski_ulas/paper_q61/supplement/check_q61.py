"""Exact checks for the note 'Zero sets at roots of unity are not automatic in any base'.
Arithmetic in Q(zeta_d) = Q[x]/Phi_d with python-flint.  Run: python check_q61.py"""
import flint, math, sys
from functools import lru_cache
P=flint.fmpq_poly
def cyclo(d): return P(flint.fmpz_poly.cyclotomic(d).coeffs())
class F:
    def __init__(s,d): s.d=d; s.phi=cyclo(d); s.z=P([0,1])%s.phi
    def r(s,a): return a%s.phi
    def inv(s,a):
        g,u,v=a.xgcd(s.phi); assert g==1; return u%s.phi
    def zp(s,k): return s.r(s.z**(k%s.d))
def runs(N):
    """list of (lowest position, length) of the runs of bin(N), from the bottom"""
    s=bin(N)[2:][::-1]; out=[]; i=0
    while i<len(s):
        j=i
        while j<len(s) and s[j]==s[i]: j+=1
        out.append((i,j-i)); i=j
    return out
def make(d):
    K=F(d)
    @lru_cache(None)
    def gam(l):  # 2^{l-1}/(z^l-2^l)
        return K.r(P([2**(l-1)])*K.inv(K.r(K.zp(l)-2**l)))
    @lru_cache(None)
    def V(M):
        return K.r(sum((K.zp(j)*gam(M-j) for j in range(M)),P([0])))
    def U(N):  # Schubr's U(n,t) for n=N+1, via runs (depth = distance to top of run)
        return K.r(sum((K.zp(p)*V(L) for p,L in runs(N)),P([0])))
    def Uword(w):  # U of an arbitrary word (string, most significant first)
        s=w[::-1]; tot=P([0]); i=0
        while i<len(s):
            j=i
            while j<len(s) and s[j]==s[i]: j+=1
            tot+=K.zp(i)*V(j-i); i=j
        return K.r(tot)
    return K,gam,V,U,Uword
# 0. run formula spot check at t=-1 against determinants (Schubr Thm 3.3), N<=40
from fractions import Fraction as Fr
def s_t(v,t): return sum(t**j for j in range(v.bit_length()) if v>>j&1)
okrun=True
K,gam,V,U,Uw=make(2)
for N in range(1,41):
    n=N+1
    H=flint.fmpz_mat(n,n,[s_t(i+j,-1) for i in range(n) for j in range(n)]).det()
    u=U(N)
    if (H==0)!=(u==0): okrun=False
print('run-formula zero test t=-1, N<=40:',okrun)
allok=True; nz_fail=[]
for d in range(2,13):
    K,gam,V,U,Uw=make(d)
    # Lemma zero words
    for E in (d,2*d):
        for L in range(1,13):
            if L%d==0: continue
            y=int(('1'*L+'0'*L)*E,2)
            if U(y)!=0: allok=False; print('zero-word fail',d,E,L)
    # Lemma product word, exact identity and nonvanishing
    for c in (3,5,7,9,11,15,21,25,27):
        l=c.bit_length(); tau=format(2**l-c,'0%db'%(l-1)); Ct=Uw('0'+tau)
        Uc1=U(c-1)
        for m in (0,1,2,3):
            for L in range(l+2,l+2+3*d):
                if L%d==0: continue
                E=d; om=K.zp(L)
                A=K.r(sum((K.zp((2*i+1)*L) for i in range(E)),P([0])))
                kappa=K.r(A*(om*Uc1+Ct))
                y=int(('1'*L+'0'*L)*E,2)
                lhs=U(2**m*c*y)
                rhs=K.r(K.zp(m)*(kappa-K.zp(l)*V(L-l))+V(L+m))
                if lhs!=rhs: allok=False; print('identity fail',d,c,m,L)
                if lhs==0: nz_fail.append((d,c,m,L))
print('zero words + product identity exact for d=2..12:',allok)
print('cases with U(2^m c y_L)=0 (expected none):',nz_fail)
# divisibility K | y_L when E = d*K*phi(K)
from sympy import totient
dv=all(int(('1'*L+'0'*L)*(d*Kk*int(totient(Kk))),2)%Kk==0 for d in (2,3,4) for Kk in (3,5,9,15,25,27) for L in (1,2,3,5,7))
print('divisibility K | y_L:',dv)
# Psi expansion of V_M (Lemma): V_M = -(1/2)S_M -(1/2)z^M Delta + (1/2)Psi(z^M 2^-M), numerically
import mpmath as mp; mp.mp.dps=40; mx=0
for d in (2,3,5,6):
    z=mp.exp(2j*mp.pi/d)
    Delta=mp.nsum(lambda m: 1/(2**m-z**m),[1,mp.inf])
    Psi=lambda w: mp.nsum(lambda k: w/(2**k-z**k*w),[1,mp.inf])
    for M in range(1,25):
        Vm=sum(z**j*2**(M-j-1)/(z**(M-j)-2**(M-j)) for j in range(M))
        S=(1-z**M)/(1-z)
        mx=max(mx,abs(Vm-(-S/2-z**M*Delta/2+Psi(z**M/2**M)/2)))
print('V_M expansion max error:',mp.nstr(mx,5))
print('ALL OK' if okrun and allok and not nz_fail and dv and mx<1e-30 else 'FAIL')
