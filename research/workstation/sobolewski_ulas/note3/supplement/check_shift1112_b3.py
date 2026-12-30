# check_shift1112_b3.py: the shifts by eleven and twelve in base 3 (Section 12).  Exact arithmetic with python-flint.
import time
T0=time.time()
exec(open('check_shift10_b3.py').read().split('UMAX=27')[0])
F['W2']=lambda i,j:w(i+j+3); F['W4']=lambda i,j:w(i+j+5); F['H3']=lambda i,j:s(i+j+3)
def P4mu(q,x,mu):
    d,S=DS('W3',q); e,eS=DS('W3',q+1); G=bord('W3',q)
    hA,TA=DS('H4',q+1); hB,TB=DS('H4',q); gm=bord('H4',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
def up2(a,b_):
    if a==0 or b_==0: return a==b_
    z=abs(Q(a,1)/b_); p_,q2=int(z.p),int(z.q)
    while p_%2==0: p_//=2
    while q2%2==0: q2//=2
    return p_==1 and q2==1
print("=== Lemma W4: D^(4), G^(4), sigma^(4), zero sets; q<45 ===")
for q in range(0,45):
    D1,S1=DS('W1',q); D1v,S1v=DS('W1',q+1); D2,S2=DS('W2',q); G1=bord('W1',q); G2=bord('W2',q)
    assert abs(bord('W4',3*q))==abs(G1*D1*D2),q
    assert abs(bord('W4',3*q+1))==abs(D1v*G1*D2),q
    assert abs(bord('W4',3*q+2))==abs(D1v*D1v*G2),q
    d0,s0=DS('W4',3*q); d1,s1_=DS('W4',3*q+1); d2,s2_=DS('W4',3*q+2)
    if D1 and D2: assert abs(d0)==abs(D1*D1*D2*(1+2*Q(S1,D1)+Q(S2,D2))) and Q(s0,d0)==1-1/(1+2*Q(S1,D1)+Q(S2,D2)),q
    assert abs(d1)==abs(G1*G1*D2) and (d1==0 or s1_==d1),q
    if D1v and D2: assert abs(d2)==abs(D1v*D1v*D2*(1+2*Q(S1v,D1v)+Q(S2,D2))) and Q(s2_,d2)==1-1/(1+2*Q(S1v,D1v)+Q(S2,D2)),q
for n in range(0,135):
    d,S=DS('W4',n)
    assert (d!=0)==any(inD(e) for e in range(n-1,n+5)),n
    if d==0: assert S==0,n
    else: assert 0<=Q(S,d)<=1,n
    assert (bord('W4',n)!=0)==(lambda q,r: (inD(q) or inD(q+1)) if r<2 else (inD(q) or inD(q+1) or inD(q+2)))(*divmod(n,3)),n
print("ok", round(time.time()-T0,1),"s")
print("=== red11 and the k=12 formulas, n<90 ===")
for n in range(1,90):
    hh=int(fmpz_mat(n,n,[s(i+j+11) for i in range(n) for j in range(n)]).det())
    q,r=divmod(n,3)
    if r!=1:
        m=q if r==0 else q+1
        d4,S4=DS('W4',q); d3,S3=DS('W3',m); h4,T4=DS('H4',m)
        if not(d4 and d3): continue
        f=d4*d3*(h4+(1+Q(1,2)*(Q(S4,d4)-Q(S3,d3)))*T4)
    else:
        d4,S4=DS('W4',q)
        if not d4: continue
        P,Ph=P4mu(q,2+Q(S4,2*d4),1); f=d4*P
    assert up2(hh,f),n
    h12=int(fmpz_mat(n,n,[s(i+j+12) for i in range(n) for j in range(n)]).det())
    p,r=divmod(n,3)
    if r<2:
        d4,S4=DS('W4',p); h4,T4=DS('H4',p+r)
        f=d4*d4*(h4+Q(3,2)*Q(S4,d4)*T4) if d4 else 0
        assert (h12==0 and f==0) or up2(h12,f),n
    else:
        assert up2(h12,DS('H4',p+1)[1]*bord('W4',p)**2),n
print("ok", round(time.time()-T0,1),"s")
print("=== P^(4,1): q=3u+1 and closed forms / bounds; u<27 ===")
for u in range(0,27):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1)
    if inD(u) or inD(u+1):
        q=3*u+1; P,Ph=P4mu(q,Q(11,5),1); assert Ph==0
        d=DS('W3',q)[0]; T4=DS('H4',q+1)[1]
        assert P*2==d*T4*(Q(S1v,D1v)-Q(S1u,D1u)) and P!=0,u
    for q in (3*u,3*u+2):
        if q==0: continue
        P,Ph=P4mu(q,0,1)
        if not Ph: continue
        V=Q(P,Ph); hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1)
        if u%3==2:
            p=u//3; Dp,Sp=DS('W',p+1)
            tt=2*Q(Sp,Dp)+(Q(*DS('W1',p+1)[::-1]) if q==3*u+2 else Q(*DS('W1',p)[::-1]))
            base=Q(hv,Tv) if q==3*u+2 else Q(hu,Tu)
            assert V==base-tt*tt*(2*tt-1)/(2*(1+tt)*(1+2*tt)),u
        elif (inD(u) or inD(u+1)) and u>=3:
            base=Q(hv,Tv) if q==3*u+2 else Q(hu,Tu)
            assert V>base-Q(7,6),(u,q)
print("ok", round(time.time()-T0,1),"s")
print("=== Theorems for k=11,12, n<400 (mod 2^61-1) ===")
PR=2**61-1
for k in (11,12):
    for n in range(1,400):
        A=nmod_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)],PR)
        assert (A.det()!=0)==any(inD(e) for e in range(n-2,n+k+1)),(k,n)
print("ok", round(time.time()-T0,1),"s")
print("=== case lists, n<300000 ===")
def win(m,a,b_): return any(inD(e) for e in range(m+a,m+b_+1))
def T4nz(m):
    u,r=divmod(m,3)
    return (inD(u) or inD(u-1) or inD(u+1)) if r==0 else (inD(u) or inD(u+1))
def G4nz(p):
    q,r=divmod(p,3)
    return (inD(q) or inD(q+1)) if r<2 else (inD(q) or inD(q+1) or inD(q+2))
for n in range(1,300000):
    q,rho=divmod(n,3); u,rr=divmod(q,3)
    if win(n,-2,11):   # k=11
        if rho==0: assert win(q,-1,4) and win(q,-1,3),n
        if rho==2: assert win(q,-1,4) and win(q+1,-1,3),n
        if rho==1:
            assert win(q,-1,4),n
            ok=inD(u) or inD(u+1)
            if not ok and rr==0: ok=inD(u-1) and win(3*u+1,-2,4)
            if not ok and rr==2: ok=inD(u+2) and win(3*u+2,-2,4)
            assert ok,n
        if rho!=1:
            m=q if rho==0 else q+1
            assert T4nz(m) or win(m,-2,4),n
    w12=win(n,-2,12); p=q
    if rho<2:
        assert w12==win(p,-1,4),n
    else:
        assert w12==(G4nz(p) and T4nz(p+1)),n
print("ok", round(time.time()-T0,1),"s")
print("all checks passed")
