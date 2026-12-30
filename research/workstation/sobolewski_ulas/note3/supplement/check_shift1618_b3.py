# check_shift1618_b3.py: the shifts by sixteen, seventeen and eighteen in base 3 (Section 12).
# Exact arithmetic with python-flint.  Reads check_shift1315_b3.py and check_shift10_b3.py (run in this folder).
import time
T0=time.time()
exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H6']=lambda i,j:s(i+j+6); F['W6']=lambda i,j:w(i+j+7)
def P6(q,x,mu):     # P^{(6,mu)}_q(x) with (H6,W5), and Phi^{(6)}_q
    d,S=DS('W5',q); e,eS=DS('W5',q+1); G=bord('W5',q)
    hA,TA=DS('H6',q+1); hB,TB=DS('H6',q); gm=bord('H6',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
UM=27
def hats(u):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    D2u,S2u=DS('W2',u); D2v,S2v=DS('W2',u+1)
    H=dict(s=Q(S1u,D1u) if D1u else None, sp=Q(S1v,D1v), t2=Q(S2u,D2u), t2p=Q(S2v,D2v) if D2v else None, th1=Q(hv,Tv))
    if D1u and Tu:
        dl=Q(D1v,D1u); gg=Q(G1,D1u)
        H.update(r=Q(Tv,Tu)/(c*dl), D=gg*gg/dl, th0=Q(hu,Tu), W=gg*Q(gh,Tu)/dl)
        H['be']=H['th0']-H['th1']
    return H
print("=== Lemma H6: T, theta, zero sets, h_{3u+2}, last entries; u <",UM,"===")
for u in range(0,UM):
    D2,S2=DS('W2',u); D2v,S2v=DS('W2',u+1); G2=bord('W2',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    h=[DS('H6',3*u+r)[0] for r in range(4)]; T=[DS('H6',3*u+r)[1] for r in range(4)]
    g=[bord('H6',3*u+r) for r in range(3)]
    assert T[2]==0 and Tu*T[1]==Tv*T[0],u
    assert T[0]==(-1)**u*c**(2*u)*D2*D2*Tu and T[1]==(-1)**u*c**(2*u)*D2*D2*Tv,u
    if T[0]: assert Q(h[0],T[0])==Q(hu,Tu)+Q(3,2)*Q(S2,D2) and Q(h[0],T[0])>0,u
    if T[1]: assert Q(h[1],T[1])==Q(hv,Tv)+Q(3,2)*Q(S2,D2) and Q(h[1],T[1])>0,u
    if u>=1: assert (T[0]!=0)==(inD(u) or inD(u-1) or inD(u+1)),u
    assert (T[1]!=0)==(inD(u) or inD(u+1) or inD(u+2)),u
    assert D2*D2*h[2]==-G2*G2*T[1] and c*c*D2v*D2v*h[2]==G2*G2*T[3],u
    assert g[0]*Tv==T[1]*gh and g[1]*D2==-T[1]*G2 and c*D2v*g[2]==T[3]*G2,u
print("ok", round(time.time()-T0,1),"s")
print("=== Lemma W6 (exact signs, q<45; zero sets n<135) and last entries of W5 (q<40) ===")
for q in range(0,45):
    D2,S2=DS('W2',q); D2v,S2v=DS('W2',q+1); G2=bord('W2',q); sg=(-1)**q
    d=[DS('W6',3*q+r) for r in range(3)]; G=[bord('W6',3*q+r) for r in range(3)]
    assert d[0][0]==sg*(D2**3+3*S2*D2*D2) and d[1][0]==sg*G2*G2*D2 and d[2][0]==sg*G2*G2*D2v,q
    assert d[1][1]==d[1][0] and d[2][1]==d[2][0],q
    if D2: assert Q(d[0][1],d[0][0])==1-1/(1+3*Q(S2,D2)),q
    assert G[0]==sg*G2*D2*D2 and G[1]==0 and G[2]==-sg*G2*D2v*D2v,q
for n in range(0,135):
    dd,S=DS('W6',n)
    assert (dd!=0)==win(n,-1,6),n
    if dd==0: assert S==0,n
    else: assert 0<=Q(S,dd)<=1,n
for u in range(0,40):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    D2,S2=DS('W2',u); D2v,S2v=DS('W2',u+1); G2=bord('W2',u)
    if D1v and D2 and DS('W5',3*u+1)[0]:
        assert Q(bord('W5',3*u),DS('W5',3*u+1)[0])==Q(G1,D1v)/(1+Q(S1v,D1v)+2*Q(S2,D2)),u
    if G2 and DS('W5',3*u+2)[0]: assert Q(bord('W5',3*u+1),DS('W5',3*u+2)[0])==Q(D2,G2),u
    if D1v and D2v and DS('W5',3*u+3)[0]:
        assert Q(bord('W5',3*u+2),DS('W5',3*u+3)[0])==Q(G2,D2v)/(1+Q(S1v,D1v)+2*Q(S2v,D2v)),u
print("ok", round(time.time()-T0,1),"s")
print("=== reduction formulas for k=16,17,18, n<75 ===")
for n in range(1,75):
    q,rho=divmod(n,3)
    d5,S5=DS('W5',q); d6,S6=DS('W6',q)
    h=int(fmpz_mat(n,n,[s(i+j+16) for i in range(n) for j in range(n)]).det())
    if rho==0:
        h6,T6=DS('H6',q); f=d5*d5*(h6+(2-Q(3,2)*Q(S5,d5))*T6) if d5 else None
    elif rho==1:
        f=d5*P6(q,1+Q(S5,2*d5),2)[0] if d5 else None
    else:
        e5,eS5=DS('W5',q+1); f=e5*P6(q,1+Q(eS5,2*e5),2)[0] if e5 else None
    assert f is None or up2(h,f),(16,n)
    h=int(fmpz_mat(n,n,[s(i+j+17) for i in range(n) for j in range(n)]).det())
    if rho==0:
        h6,T6=DS('H6',q); f=d6*d5*(h6+(1+(Q(S6,d6)-Q(S5,d5))/2)*T6) if d5 and d6 else None
    elif rho==1:
        f=d6*P6(q,2+Q(S6,2*d6),1)[0] if d6 else None
    else:
        e5,eS5=DS('W5',q+1); h6,T6=DS('H6',q+1)
        f=d6*e5*(h6+(1+(Q(S6,d6)-Q(eS5,e5))/2)*T6) if d6 and e5 else None
    assert f is None or up2(h,f),(17,n)
    h=int(fmpz_mat(n,n,[s(i+j+18) for i in range(n) for j in range(n)]).det())
    if rho<2:
        h6,T6=DS('H6',q+rho); f=d6*d6*(h6+Q(3,2)*Q(S6,d6)*T6) if d6 else 0
    else:
        f=DS('H6',q+1)[1]*bord('W6',q)**2
    assert up2(h,f),(18,n)
print("ok", round(time.time()-T0,1),"s")
print("=== the cases of P^(6,mu)_q/Phi^(6)_q, q=3u+rho', u <",UM,"===")
cnt=0
for u in range(2,UM):
    for rp in range(3):
        q=3*u+rp
        if not (inD(u) or inD(u+1) or (rp>0 and inD(u+2))): continue
        H=hats(u)
        for mu in (1,2):
            P,Ph=P6(q,Q(0),mu); assert Ph!=0,(u,rp)
            V=Q(P,Ph)
            if rp==1:
                assert V==H['th1']+(H['t2']-H['sp'])/2+3*mu-Q(7,2)-Q(mu*mu,2),(u,rp,mu); base=H['th1']
            elif rp==2:
                assert V==H['th1']+(H['t2p']-H['sp'])/2+3*mu-Q(7,2)-Q(mu*mu,2),(u,rp,mu); base=H['th1']
            else:
                M0=1+H['s']+2*H['t2']; M1=1+H['sp']+2*H['t2']
                assert V==H['th0']+2*mu-3-Q(mu*mu,2)*(1-1/M0)+Q(3,2)*H['t2']-(M0*H['r']*H['be']+Q(mu*mu,2)*H['D']/M0+mu*H['W'])/(M0*H['r']+M1),(u,rp,mu)
                base=H['th0']
                if u%3==2:
                    p=u//3; Dp,Sp=DS('W',p+1); tt=2*Q(Sp,Dp)+Q(*DS('W1',p)[::-1]); t2=H['t2']
                    cf=(3*t2*t2-t2*tt-t2-tt-2)/(2*(t2+1)) if mu==1 else (6*t2*t2-2*t2*tt-2*tt+3)/(4*(t2+1))
                    assert V-base==cf,(u,mu)
            assert V-base>(-1 if mu==2 else -Q(5,2)),(u,rp,mu)
            assert (V+1>0) if mu==2 else (V+2>0),(u,rp,mu)
            cnt+=1
for u in range(1,UM):
    if not(inD(u) or inD(u+1)):
        if inD(u-1):
            for mu,x in ((2,Q(3,2)),(1,Q(5,2))):
                P,Ph=P6(3*u,x,mu); assert Ph==0 and P==DS('W5',3*u)[0]*DS('H6',3*u+1)[0] and P!=0,u
        if inD(u+2):
            for mu,x in ((2,Q(3,2)),(1,Q(5,2))):
                P,Ph=P6(3*u,x,mu); assert Ph==0 and P==c*DS('W5',3*u+1)[0]*DS('H6',3*u)[0] and P!=0,u
print("ok",cnt,"cases", round(time.time()-T0,1),"s")
print("=== Theorems for k=16,17,18, n<400 (mod 2^61-1), and the set of k=18 against Conjecture rule ===")
def inG(m,l): return 3**(l-1)+2<=m%3**l<=3**l-3**(l-1)-1
def conj_zero(n,k):
    return any(inG(n,l) and inG(n+k,l) for l in range(1,14))
def set18(n):
    p,rho=divmod(n,3)
    if rho<2: return win(p,-1,6)
    return p%3!=1 and (inD(p//3) or inD(p//3+1) or inD(p//3+2))
PR=2**61-1
for k in (16,17,18):
    for n in range(1,400):
        A=nmod_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)],PR)
        nz=(A.det()!=0)
        assert nz==(not conj_zero(n,k)),(k,n)
        if k<18: assert nz==win(n,-2,k),(k,n)
        else: assert nz==set18(n),n
print("ok", round(time.time()-T0,1),"s")
print("=== case lists, n<300000 ===")
def T6nz(m):
    u,r=divmod(m,3)
    if r==2 or m==0: return False
    return (inD(u) or inD(u-1) or inD(u+1)) if r==0 else (inD(u) or inD(u+1) or inD(u+2))
def ucase6(q):
    u,rp=divmod(q,3)
    if inD(u) or inD(u+1): return True
    if rp>0 and inD(u+2): return True
    if rp==0 and inD(u-1): return win(3*u+1,-2,6) and win(3*u,-1,5)
    if rp==0 and inD(u+2): return win(3*u,-2,6) and win(3*u+1,-1,5)
    return False
for n in range(1,300000):
    q,rho=divmod(n,3)
    if win(n,-2,16):
        if rho==0: assert win(q,-1,5) and (T6nz(q) or win(q,-2,6)),n
        if rho==1: assert win(q,-1,5) and ucase6(q),n
        if rho==2: assert win(q+1,-1,5) and ucase6(q),n
    if win(n,-2,17):
        if rho==0: assert win(q,-1,6) and win(q,-1,5) and (T6nz(q) or win(q,-2,6)),n
        if rho==1: assert win(q,-1,6) and ucase6(q),n
        if rho==2: assert win(q,-1,6) and win(q+1,-1,5) and (T6nz(q+1) or win(q+1,-2,6)),n
    assert win(n,-2,16)==(not conj_zero(n,16)) and win(n,-2,17)==(not conj_zero(n,17)),n
    assert set18(n)==(not conj_zero(n,18)),n
print("ok", round(time.time()-T0,1),"s")
print("all checks passed")
