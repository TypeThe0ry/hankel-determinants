# check_shift10_b3.py: the shift by ten in base 3 (Section 12).  Exact arithmetic with python-flint.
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
F={'W':lambda i,j:w(i+j+1),'W1':lambda i,j:w(i+j+2),'W3':lambda i,j:w(i+j+4),
   'H1':lambda i,j:s(i+j+1),'H2':lambda i,j:s(i+j+2),'H4':lambda i,j:s(i+j+4)}
def M(f,r,cc): return fmpz_mat(r,cc,[F[f](i,j) for i in range(r) for j in range(cc)])
@lru_cache(None)
def DS(f,n):
    if n==0: return (1,0)
    A=M(f,n,n)
    B=fmpz_mat(n+1,n+1,[(A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return (int(A.det()),int(-B.det()))
@lru_cache(None)
def bord(f,n):
    return int(fmpz_mat(n+1,n+1,[(F[f](i,j) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det())
Q=fmpq
def ratio(a,b_): return Q(a,b_)
def P2(u,x,mu=2):   # P^{(2,mu)}_u(x) with (H2,W1), and Phihat_u
    d,S=DS('W1',u); e,eS=DS('W1',u+1); G=bord('W1',u)
    hA,TA=DS('H2',u+1); hB,TB=DS('H2',u); gm=bord('H2',u)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
def P4(q,x):        # P^{(4)}_q(x) with (H4,W3), mu=2
    d,S=DS('W3',q); e,eS=DS('W3',q+1); G=bord('W3',q)
    hA,TA=DS('H4',q+1); hB,TB=DS('H4',q); gm=bord('H4',q)
    P=d*hA+c*e*hB+((x+1)*d-2*S)*TA+c*((x+1)*e-2*eS)*TB-4*G*gm
    return P, d*TA+c*e*TB
UMAX=27
print("=== Lemma on H^(4): ratios of T^(4), theta^(4), last entries, positivity; u <",UMAX,"===")
for u in range(0,UMAX):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    Phih=D1u*Tv+c*D1v*Tu
    T=[DS('H4',3*u+r)[1] for r in range(4)]; h=[DS('H4',3*u+r)[0] for r in range(4)]
    # T^(4)_{3u+2} = -c (D1_{u+1}/D1_u) T^(4)_{3u+1}
    assert D1u*T[2]==-c*D1v*T[1],u
    assert T[1]*D1u*Tu==T[0]*Phih,u
    assert T[2]*c*D1v*Tv==T[3]*Phih,u
    if T[0]: assert Q(h[0],T[0])==Q(hu,Tu)+2-Q(3,2)*Q(S1u,D1u) and Q(h[0],T[0])>0,u
    if T[1]:
        P,Ph=P2(u,1+Q(S1u,2*D1u)); assert Q(h[1],T[1])==Q(P,Ph) and Q(h[1],T[1])>0,u
    if T[2]:
        P,Ph=P2(u,1+Q(S1v,2*D1v)); assert Q(h[2],T[2])==Q(P,Ph) and Q(h[2],T[2])>0,u
    for r in (1,2): assert (T[r]!=0)==(inD(u) or inD(u+1)),(u,r)
    if T[0] and D1u: assert bord('H4',3*u)*Tu==T[0]*(gh+c*Q(G1,D1u)*Tu),u
    if T[3] and D1v and Tv: assert bord('H4',3*u+2)*Tv==T[3]*(gh-Q(G1,D1v)*Tv),u
print("ok", round(time.time()-T0,1),"s")
print("=== W^(3): last entries at 3u+1 and 3u+3 ===")
for u in range(0,40):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    if G1 and D1u:
        assert Q(bord('W3',3*u),DS('W3',3*u+1)[0])==Q(D1u,G1),u
    if D1v:
        assert Q(bord('W3',3*u+2),DS('W3',3*u+3)[0])==Q(G1,D1v)/(1+3*Q(S1v,D1v)),u
print("ok", round(time.time()-T0,1),"s")
print("=== red10: det H^(10)_n, n<100 ===")
for n in range(1,100):
    A=fmpz_mat(n,n,[s(i+j+10) for i in range(n) for j in range(n)]); hh=int(A.det())
    q,r=divmod(n,3)
    if r==0:
        d,S=DS('W3',q); h4,T4=DS('H4',q)
        if not d: continue
        f=d*d*(h4+(2-Q(3,2)*Q(S,d))*T4)
    else:
        m=q if r==1 else q+1
        d,S=DS('W3',m)
        if not d: continue
        P,Ph=P4(q,1+Q(S,2*d)); f=d*P
    # equality up to sign and a power of c
    if hh==0 or f==0: assert hh==0 and f==0,n
    else:
        z=abs(Q(hh,1)/f); p_,q2=int(z.p),int(z.q)
        while p_%2==0: p_//=2
        while q2%2==0: q2//=2
        assert p_==1 and q2==1,n
print("ok", round(time.time()-T0,1),"s")
print("=== P^(4)/Phi: q=3u+1 (Phi=0), closed forms at q=3u+2 (u=3p+2) and q=3u (u=3p+2), lower bounds; u<",UMAX,"===")
for u in range(0,UMAX):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    # q = 3u+1
    if inD(u) or inD(u+1):
        q=3*u+1; P,Ph=P4(q,Q(7,5)); assert Ph==0,u
        d=DS('W3',q)[0]; T4=DS('H4',q+1)[1]
        assert P*2==d*T4*(Q(S1v,D1v)-Q(S1u,D1u)) and P!=0,u
    for q in (3*u,3*u+2):
        if q==0: continue
        P,Ph=P4(q,0)
        if not Ph: continue
        V=Q(P,Ph)
        hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1)
        if u%3==2 and u>=2:
            p=u//3; hp,Tp=DS('H1',p+1); Dp,Sp=DS('W',p+1)
            if q==3*u+2:
                tp=2*Q(Sp,Dp)+Q(DS('W1',p+1)[1],DS('W1',p+1)[0])
                assert V==Q(hv,Tv)+(3+12*tp+11*tp**2-4*tp**3)/(4*(1+tp)*(1+2*tp)),u
            else:
                ta=2*Q(Sp,Dp)+Q(DS('W1',p)[1],DS('W1',p)[0])
                thA=Q(*DS('H4',3*u+1))
                assert thA==Q(hp,Tp)+1+Q(S1u,2*D1u)+Q(3,2)-Q(3,2)*Q(Sp,Dp),u
                assert V==thA-(3+6*ta-ta**2)/(4*(1+ta)*(1+2*ta)),u
        elif (inD(u) or inD(u+1)) and u>=3:
            base=Q(hv,Tv) if q==3*u+2 else Q(hu,Tu)
            assert V>base,(u,q)
print("ok", round(time.time()-T0,1),"s")
print("=== Theorem for k=10, n<400 (mod 2^61-1) and the window ===")
PR=2**61-1
for n in range(1,400):
    A=nmod_mat(n,n,[s(i+j+10) for i in range(n) for j in range(n)],PR)
    assert (A.det()!=0)==any(inD(e) for e in range(n-2,n+11)),n
print("ok", round(time.time()-T0,1),"s")
print("=== coverage of the case analysis, n < 300000 ===")
def Dnz3(m): return any(inD(e) for e in range(m-1,m+4))
def fourwin(m): return any(inD(e) for e in range(m-2,m+5))
for n in range(1,300000):
    if not any(inD(e) for e in range(n-2,n+11)): continue
    q,rho=divmod(n,3); m=q+1 if rho==2 else q
    assert Dnz3(m),n
    if rho==0:
        u,rr=divmod(q,3)
        Tnz=(inD(u) or inD(u-1) or inD(u+1)) if rr==0 else (inD(u) or inD(u+1))
        assert Tnz or fourwin(q),n
    else:
        u,rr=divmod(q,3)
        ok=inD(u) or inD(u+1)
        if rr==0 and not ok: ok=(rho==1 and inD(u-1) and fourwin(3*u+1))
        if rr==2 and not ok: ok=(rho==2 and inD(u+2) and fourwin(3*u+2))
        assert ok,n
print("ok", round(time.time()-T0,1),"s")
print("all checks passed")
