# check_shift67_b3.py: Section 12 (shifts by six and seven, base 3)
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

print("=== Lemma tri (j=1,2): det and 1^T adj 1 of H^(3j), n<120 ===")
for j,(Hj,Wj,H3j) in ((1,('H1','W1','H3')),(2,('H2','W2',None))):
    Hbig=(lambda i,jj: s(i+jj+3)) if j==1 else (lambda i,jj: s(i+jj+6))
    for n in range(1,120):
        A=fmpz_mat(n,n,[Hbig(i,jj) for i in range(n) for jj in range(n)])
        B=fmpz_mat(n+1,n+1,[(A[i,k] if i<n and k<n else (0 if i==n and k==n else 1)) for i in range(n+1) for k in range(n+1)])
        h,T=int(A.det()),int(-B.det())
        p,r=divmod(n,3)
        if r in (0,1):
            n0=p+r; D,S=DS(Wj,p); hj,Tj=DS(Hj,n0)
            sg=(-1)**p*c**(2*p)
            assert 2*h==sg*(2*D*D*hj+3*D*S*Tj),(j,n)
            assert T==sg*D*D*Tj,(j,n)
        else:
            G=bord(Wj,p); hj,Tj=DS(Hj,p+1)
            assert T==0 and abs(h)==c**(2*p)*abs(Tj)*G*G,(j,n)
print("ok", round(time.time()-T0,1),"s")

print("=== Lemma G2, n<150 ===")
for n in range(0,150):
    q,r=divmod(n,3); g2=bord('W2',n)
    if r==0: f=bord('W',q)*DS('W1',q)[0]**2
    elif r==1: f=DS('W',q+1)[0]*bord('W1',q)*DS('W1',q)[0]
    else: f=DS('W',q+1)[0]*bord('W1',q)*DS('W1',q+1)[0]
    assert abs(g2)==abs(f),n
    assert (g2!=0)==(inD(n) or inD(n+1) or inD(n+2)),n
print("ok", round(time.time()-T0,1),"s")

def P3(q,x):
    d,S=DS('W2',q); e,eS=DS('W2',q+1); G=bord('W2',q)
    hA,TA=DS('H3',q+1); hB,TB=DS('H3',q); gm=bord('H3',q)
    P=d*hA+c*e*hB+((x+1)*d-2*S)*TA+c*((x+1)*e-2*eS)*TB-4*G*gm
    return P, d*TA+c*e*TB

print("=== Lemma red7 (exact, up to sign and powers of 2), n<100 ===")
for n in range(1,100):
    A=fmpz_mat(n,n,[s(i+j+7) for i in range(n) for j in range(n)]); h=int(A.det())
    q,r=divmod(n,3)
    if r==0:
        d,S=DS('W2',q); hh,TT=DS('H3',q); f=d*(4*d*hh+TT*(8*d-6*S))
    elif r==1:
        d,S=DS('W2',q); P,Phi=P3(q,1); f=d*P+q_(S,2)*Phi
    else:
        d,S=DS('W2',q+1); P,Phi=P3(q,1); f=d*P+q_(S,2)*Phi
    assert (h==0)==(f==0),n
    if h: assert up2(h,f),n
print("ok", round(time.time()-T0,1),"s")

print("=== Lemma last3 (inverse entries), u<30 ===")
cnt=0
for u in range(0,30):
    if inD(u) and u>=1:
        assert lastentry('H3',3*u+1)==q_(bord('H1',u),DS('H1',u+1)[1])/th('H3',3*u+1)
        assert lastentry('W2',3*u+1)==q_(bord('W',u),DS('W',u+1)[0])/(1+sig('W',u+1)+2*sig('W1',u)); cnt+=1
    if inD(u) or inD(u+1):
        e=q_(DS('W1',u)[0],bord('W1',u))
        assert lastentry('H3',3*u+2)==e and lastentry('W2',3*u+2)==e
        v=q_(bord('W1',u),DS('W1',u+1)[0])
        assert lastentry('H3',3*u+3)==v/(2*th('H3',3*u+3))
        assert lastentry('W2',3*u+3)==v/(1+sig('W',u+1)+2*sig('W1',u+1)); cnt+=1
print("ok (%d cases)"%cnt, round(time.time()-T0,1),"s")

print("=== Propositions q71, q70 and cases (i)-(iii), needed q<150 ===")
need=lambda q: any(inD(q+x) for x in (-1,0,1,2,3))
cnt=0
for q in range(0,150):
    if not need(q): continue
    u,rr=divmod(q,3)
    for x in (fmpq(1),fmpq(7,5),fmpq(3,2)):
        P,Phi=P3(q,x)
        if rr==1:
            assert Phi!=0 and q_(P,Phi)==th('H1',u+1)+x+(1+sig('W1',u)-sig('W',u+1))/2,q
        elif rr==2:
            assert Phi!=0 and q_(P,Phi)==th('H1',u+1)+x+(1+sig('W1',u+1)-sig('W',u+1))/2,q
        elif inD(u) and u>=1:
            D0,S0=DS('W',u); D1_,S1_=DS('W',u+1); G=bord('W',u)
            h0,Tu=DS('H1',u); h1,Tu1=DS('H1',u+1); gm=bord('H1',u)
            dl=q_(D1_,D0); r=q_(Tu1,c*D1_*Tu)*D0; g=q_(G,D0); De=sig('W',u+1)-sig('W',u); ww=g*gm/Tu
            L=1+sig('W',u)+2*sig('W1',u)
            Fv=2*(r+1)-2*ww/dl-ww*ww*L/(2*De*dl*dl); E=De+(r+1)*L
            assert ww>=0 and Fv/E>0
            assert Phi!=0 and q_(P,Phi)==th('H3',q)+x-1+Fv/E,q
        elif u==0:
            pass
        elif inD(u-1) and inD(u+1):
            assert Phi==0 and P==DS('W2',q)[0]*DS('H3',q+1)[1]*(th('H3',q+1)-th('H3',q)) and P!=0,q
        elif inD(u-1):
            assert P==DS('W2',q)[0]*DS('H3',q+1)[0]!=0,q
        else:
            assert inD(u+1) and P==c*DS('W2',q+1)[0]*DS('H3',q)[0]!=0,q
        cnt+=1
assert int(fmpz_mat(1,1,[s(7)]).det())==3 and int(fmpz_mat(2,2,[s(7),s(8),s(8),s(9)]).det())==-13
print("ok (%d checks)"%cnt, round(time.time()-T0,1),"s")

print("=== Theorem sixseven (nonvanishing mod 2^61-1), n<400 ===")
pr=2**61-1
for k in (6,7):
    for n in range(1,400):
        d=nmod_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)],pr).det()
        assert (int(d)!=0)==any(inD(e) for e in range(n-2,n+k+1)),(k,n)
print("ok", round(time.time()-T0,1),"s")
print("all checks passed")
