# check_shift89_b3.py: Section 12, shifts by eight and nine in base 3
# Exact integer/rational arithmetic with python-flint; the theorem itself modulo 2^61-1.
import time
from functools import lru_cache
from flint import fmpz_mat, fmpq_mat, fmpq, nmod_mat
T0=time.time()
b=3; c=2
def nu(x):
    k=0
    while x%b==0: x//=b; k+=1
    return k
def s(x):
    t=0
    while x: t+=x%b; x//=b
    return t
def inD(x):
    if x<0: return False
    while x:
        if x%b not in (0,b-1): return False
        x//=b
    return True
w=lambda x:1+nu(x)
F={'W':lambda i,j:w(i+j+1),'W1':lambda i,j:w(i+j+2),'W2':lambda i,j:w(i+j+3),
   'H1':lambda i,j:s(i+j+1),'H2':lambda i,j:s(i+j+2),'H3':lambda i,j:s(i+j+3)}
def M(f,r,cc): return fmpz_mat(r,cc,[F[f](i,j) for i in range(r) for j in range(cc)])
@lru_cache(None)
def DS(f,n):
    """(det A_n, 1^T adj(A_n) 1)"""
    if n==0: return (1,0)
    A=M(f,n,n)
    B=fmpz_mat(n+1,n+1,[(A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return (int(A.det()),int(-B.det()))
@lru_cache(None)
def bord(f,n):
    """det [A_{(n+1) x n} | 1]"""
    return int(fmpz_mat(n+1,n+1,[(F[f](i,j) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det())
def q_(a,b_): return fmpq(a,b_)
def sig(f,n):
    d,S=DS(f,n); return q_(S,d)
def th(f,n):
    h,T=DS(f,n); return q_(h,T)
def lastentry(f,n):
    A=fmpq_mat(M(f,n,n)); x=A.solve(fmpq_mat(n,1,[1]*n)); return x[n-1,0]
def up2(a,b_):
    """a/b_ equals +-2^k"""
    if b_==0 or a==0: return a==b_
    r=fmpq(a,b_); p,q=abs(int(r.p)),int(r.q)
    while p%2==0: p//=2
    while q%2==0: q//=2
    return p==1 and q==1

F['W3']=lambda i,j:w(i+j+4)
from flint import nmod_mat
def Pt(q,x):
    d,S=DS('W2',q); e,eS=DS('W2',q+1); G=bord('W2',q)
    hA,TA=DS('H3',q+1); hB,TB=DS('H3',q); gm=bord('H3',q)
    P=d*hA+c*e*hB+((x-1)*d-q_(S,2))*TA+c*((x-1)*e-q_(eS,2))*TB-2*G*gm
    return P, d*TA+c*e*TB
# W3 formulas
for n in range(0,120):
    q,r=divmod(n,3); d,S=DS('W3',n)
    if r==0: D1,S1=DS('W1',q); f=D1**3+3*D1*D1*S1; f1=3*D1*D1*S1
    elif r==1: f=f1=bord('W1',q)**2*DS('W1',q)[0]
    else: f=f1=bord('W1',q)**2*DS('W1',q+1)[0]
    assert (d,S)==(f,f1) or (d,S)==(-f,-f1),n
    assert (d!=0)==any(inD(e) for e in range(n-1,n+4)),n
print('Lemma W3 (formulas up to sign, zero set), n<120: ok')
for n in range(1,100):
    A=fmpz_mat(n,n,[s(i+j+8) for i in range(n) for j in range(n)]); h=int(A.det())
    q,r=divmod(n,3)
    if r==0:
        D3,S3=DS('W3',q); D2,S2=DS('W2',q); hh,TT=DS('H3',q); f=c*D3*D2*hh+TT*(c*D3*D2+S3*D2-S2*D3)
    elif r==2:
        D3,S3=DS('W3',q); D2,S2=DS('W2',q+1); hh,TT=DS('H3',q+1); f=c*D3*D2*hh+TT*(c*D3*D2+S3*D2-S2*D3)
    else:
        D3,S3=DS('W3',q); P,Phi=Pt(q,2); f=c*D3*P+S3*Phi
    assert (h==0)==(f==0),n
    if h: assert up2(h,f),(n,h,f)
print('Lemma red8 and the three formulas for H^(8), n<100: ok')
need=lambda q: any(inD(q+x) for x in (-1,0,1,2,3))
for q in range(0,150):
    if not need(q): continue
    u,rr=divmod(q,3)
    for x in (fmpq(2),fmpq(5,2)):
        P,Phi=Pt(q,x)
        if rr==1: assert Phi and q_(P,Phi)==th('H1',u+1)+x-1+(sig('W1',u)-sig('W',u+1))/2,q
        elif rr==2: assert Phi and q_(P,Phi)==th('H1',u+1)+x-1+(sig('W1',u+1)-sig('W',u+1))/2,q
        elif inD(u) and u>=1:
            D0,S0=DS('W',u); D1_,S1_=DS('W',u+1); G=bord('W',u)
            h0,Tu=DS('H1',u); h1,Tu1=DS('H1',u+1); gm=bord('H1',u)
            dl=q_(D1_,D0); r=q_(Tu1,c*D1_*Tu)*D0; g=q_(G,D0); De=sig('W',u+1)-sig('W',u); ww=g*gm/Tu
            L=1+sig('W',u)+2*sig('W1',u)
            Fv=(r+1)/2-ww/dl-ww*ww*L/(2*De*dl*dl); E=De+(r+1)*L
            assert Fv/E>0 and Phi and q_(P,Phi)==th('H3',q)+x-fmpq(3,2)+Fv/E,q
        elif u==0: pass
        elif inD(u-1) and inD(u+1): assert Phi==0 and P==DS('W2',q)[0]*DS('H3',q+1)[1]*(th('H3',q+1)-th('H3',q))!=0
        elif inD(u-1): assert P==DS('W2',q)[0]*DS('H3',q+1)[0]!=0
        else: assert P==c*DS('W2',q+1)[0]*DS('H3',q)[0]!=0
print('closed forms for P^(3,1) and the cases (i)-(iii), needed q<150: ok')
pr=2**61-1
for n in range(1,400):
    d=nmod_mat(n,n,[s(i+j+8) for i in range(n) for j in range(n)],pr).det()
    assert (int(d)!=0)==any(inD(e) for e in range(n-2,n+9)),n
print('shift 8: nonvanishing pattern n<400 (mod 2^61-1): ok')

from flint import nmod_mat
def inG(m,l): r=m%3**l; return 3**(l-1)+2<=r<=3**l-3**(l-1)-1
def conj_zero(n,k): return any(inG(n,l) and inG(n+k,l) for l in range(1,14))
def Dm(a,b_): return any(inD(e) for e in range(a,b_+1))
def pred9(n):
    p,r=divmod(n,3)
    if r<2: return Dm(p-1,p+3)
    q,rr=divmod(p,3)
    return rr!=1 and (inD(q) or inD(q+1))
for n in range(1,3000):
    assert pred9(n)==(not conj_zero(n,9)),n
print('Theorem nine: stated set equals the complement of the conjecture set, n<3000: ok')
for n in range(0,150):
    q,r=divmod(n,3); g=bord('W3',n)
    if r==0: f=bord('W1',q)*DS('W1',q)[0]**2
    elif r==1: f=0
    else: f=bord('W1',q)*DS('W1',q+1)[0]**2
    assert abs(g)==abs(f),n
print('Lemma W3, bordered determinants G^(3), n<150: ok')
pr=2**61-1
for n in range(1,400):
    d=nmod_mat(n,n,[s(i+j+9) for i in range(n) for j in range(n)],pr).det()
    assert (int(d)!=0)==pred9(n),n
print('Theorem nine: nonvanishing pattern n<400 (mod 2^61-1): ok')

print("all checks passed")
