# check_shift1315_b3.py: the shifts by thirteen, fourteen and fifteen in base 3 (Section 12).
# Exact arithmetic with python-flint.  Reads check_shift10_b3.py (run in this folder).
import time
T0=time.time()
exec(open('check_shift10_b3.py').read().split('UMAX=27')[0])
F['W2']=lambda i,j:w(i+j+3); F['W4']=lambda i,j:w(i+j+5); F['W5']=lambda i,j:w(i+j+6)
F['H5']=lambda i,j:s(i+j+5)
def P5(q,x,mu):     # P^{(5,mu)}_q(x) with (H5,W4), and Phi^{(5)}_q
    d,S=DS('W4',q); e,eS=DS('W4',q+1); G=bord('W4',q)
    hA,TA=DS('H5',q+1); hB,TB=DS('H5',q); gm=bord('H5',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
def up2(a,b_):
    if a==0 or b_==0: return a==b_
    z=abs(Q(a,1)/b_); p_,q2=int(z.p),int(z.q)
    while p_%2==0: p_//=2
    while q2%2==0: q2//=2
    return p_==1 and q2==1
def win(m,a,b_): return any(inD(e) for e in range(m+a,m+b_+1))
UM=27
print("=== Lemma H5: exact relations, theta, zero sets, positivity, last entries; u <",UM,"===")
for u in range(0,UM):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    D2u,S2u=DS('W2',u); D2v,S2v=DS('W2',u+1); G2=bord('W2',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    Phih=D1u*Tv+c*D1v*Tu
    h=[DS('H5',3*u+r)[0] for r in range(4)]; T=[DS('H5',3*u+r)[1] for r in range(4)]
    g=[bord('H5',3*u+r) for r in range(3)]
    for r_,ref in enumerate([D2u*D1u*Tu, D2u*Phih, c*D2u*D1v*Tv]):
        assert up2(T[r_],ref) or (T[r_]==0 and ref==0),(u,r_)
    assert T[1]*D1u*Tu==T[0]*Phih and T[2]*Phih==c*D1v*Tv*T[1] and D2u*T[3]==-c*D2v*T[2],u
    if T[0]: assert Q(h[0],T[0])==Q(hu,Tu)+1+(Q(S2u,D2u)-Q(S1u,D1u))/2 and Q(h[0],T[0])>0,u
    if T[1]:
        P,Ph=P2(u,2+Q(S2u,2*D2u),mu=1); assert Q(h[1],T[1])==Q(P,Ph) and Q(h[1],T[1])>0,u
    if T[2]: assert Q(h[2],T[2])==Q(hv,Tv)+1+(Q(S2u,D2u)-Q(S1v,D1v))/2 and Q(h[2],T[2])>0,u
    if u>=1:
        assert (T[0]!=0)==(inD(u) or inD(u-1) or inD(u+1)),u
        assert (T[1]!=0)==(inD(u) or inD(u+1)),u
        assert (T[2]!=0)==(inD(u) or inD(u+1) or inD(u+2)),u
    if u>=1 and (inD(u) or inD(u+1)):
        assert Q(g[0],T[0])==Q(gh,Tu)+Q(G1,D1u),u
        assert Q(g[1],T[2])==Q(gh,Tv)-Q(G1,2*D1v),u
    if T[2] and D2u: assert Q(g[2],T[2])==-Q(G2,D2u),u
print("ok", round(time.time()-T0,1),"s")
print("=== Lemma W5: D^(5), G^(5), sigma^(5), zero sets; q<45 ===")
for q in range(0,45):
    D1,S1=DS('W1',q); D1v,S1v=DS('W1',q+1); D2,S2=DS('W2',q); D2v,S2v=DS('W2',q+1); G1=bord('W1',q); G2=bord('W2',q)
    sg=(-1)**q
    d=[DS('W5',3*q+r) for r in range(3)]; G=[bord('W5',3*q+r) for r in range(3)]
    assert d[0][0]==sg*(D1*D2*D2+S1*D2*D2+2*S2*D1*D2),q
    assert d[1][0]==sg*(D1v*D2*D2+S1v*D2*D2+2*S2*D1v*D2),q
    assert d[2][0]==sg*D1v*G2*G2 and d[2][1]==d[2][0],q
    assert G[0]==sg*G1*D2*D2 and G[1]==sg*D1v*G2*D2 and G[2]==-sg*D1v*D2v*G2,q
    if D1 and D2: assert Q(d[0][1],d[0][0])==1-1/(1+Q(S1,D1)+2*Q(S2,D2)),q
    if D1v and D2: assert Q(d[1][1],d[1][0])==1-1/(1+Q(S1v,D1v)+2*Q(S2,D2)),q
for n in range(0,135):
    dd,S=DS('W5',n)
    assert (dd!=0)==win(n,-1,5),n
    if dd==0: assert S==0,n
    else: assert 0<=Q(S,dd)<=1,n
    q,r=divmod(n,3)
    assert (bord('W5',n)!=0)==((inD(q) or inD(q+1)) if r==0 else (inD(q) or inD(q+1) or inD(q+2))),n
print("ok", round(time.time()-T0,1),"s")
print("=== reduction formulas for k=13,14,15, n<90 ===")
for n in range(1,90):
    q,rho=divmod(n,3)
    d4,S4=DS('W4',q); d5,S5=DS('W5',q)
    h=int(fmpz_mat(n,n,[s(i+j+13) for i in range(n) for j in range(n)]).det())
    if rho==0:
        h5,T5=DS('H5',q); f=d4*d4*(h5+(2-Q(3,2)*Q(S4,d4))*T5) if d4 else None
    elif rho==1:
        f=d4*P5(q,1+Q(S4,2*d4),2)[0] if d4 else None
    else:
        e4,eS4=DS('W4',q+1); f=e4*P5(q,1+Q(eS4,2*e4),2)[0] if e4 else None
    assert f is None or up2(h,f),(13,n)
    h=int(fmpz_mat(n,n,[s(i+j+14) for i in range(n) for j in range(n)]).det())
    if rho==0:
        h5,T5=DS('H5',q); f=d5*d4*(h5+(1+(Q(S5,d5)-Q(S4,d4))/2)*T5) if d4 and d5 else None
    elif rho==1:
        f=d5*P5(q,2+Q(S5,2*d5),1)[0] if d5 else None
    else:
        e4,eS4=DS('W4',q+1); h5,T5=DS('H5',q+1)
        f=d5*e4*(h5+(1+(Q(S5,d5)-Q(eS4,e4))/2)*T5) if d5 and e4 else None
    assert f is None or up2(h,f),(14,n)
    h=int(fmpz_mat(n,n,[s(i+j+15) for i in range(n) for j in range(n)]).det())
    if rho<2:
        h5,T5=DS('H5',q+rho); f=d5*d5*(h5+Q(3,2)*Q(S5,d5)*T5) if d5 else 0
    else:
        f=DS('H5',q+1)[1]*bord('W5',q)**2
    assert up2(h,f),(15,n)
print("ok", round(time.time()-T0,1),"s")
print("=== the cases of P^(5,mu)_q/Phi^(5)_q, q=3u+rho', u <",UM,"===")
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
cnt=0
for u in range(0,UM):
    for rp in range(3):
        q=3*u+rp
        cls = inD(u) or inD(u+1) or (rp==2 and inD(u+2))
        if not cls: continue
        H=hats(u)
        for mu in (1,2):
            x=Q(0)
            P,Ph=P5(q,x,mu)
            if u<=1: continue
            assert Ph!=0,(u,rp)
            V=Q(P,Ph)
            if rp==2:
                assert V==x+3*mu-Q(5,2)-Q(mu*mu,2)+H['th1']-Q(3,2)*H['sp'],(u,rp,mu)
                base=H['th1']
            elif rp==1:
                r,Dl,be,W,sp,t2=[H[k] for k in ('r','D','be','W','sp','t2')]; Lp=1+2*sp+t2
                br=(Lp*be+(Lp/2+mu)*Dl*r-(Lp+mu)*W+Q(mu*mu,2)*(r+1))/(Lp*(r+1)-Dl*r)
                assert V==x+2*mu-3-Q(mu*mu,2)+H['th1']+1+(t2-sp)/2+br,(u,rp,mu)
                base=H['th1']
            else:
                r,Dl,be,W,s_,t2=[H[k] for k in ('r','D','be','W','s','t2')]; L=1+2*s_+t2
                if mu==2: num=-(3*s_+5)*Dl-(4*s_+2*t2+6)*W-2*(2*s_+t2+1)*be*r+(r+1)*(4+t2+t2*t2-s_-2*s_*s_+s_*t2)
                else: num=-(3*s_+4)*Dl-(4*s_+2*t2+4)*W-2*(2*s_+t2+1)*be*r+(r+1)*(t2*t2+s_*t2-3*s_-2*s_*s_)
                assert V==x+H['th0']+num/(2*(Dl+L*(r+1))),(u,rp,mu)
                base=H['th0']
            if u%3==2 and rp<2:
                p=u//3; Dp,Sp=DS('W',p+1)
                tt=2*Q(Sp,Dp)+(Q(*DS('W1',p+1)[::-1]) if rp==1 else Q(*DS('W1',p)[::-1]))
                t2=H['t2']; num=t2*t2*(1+tt)**2
                if mu==2: num+=-t2*tt**3+t2*tt**2+4*t2*tt+2*t2-3*tt**3+4*tt**2+10*tt+4
                else: num+=-t2*tt**3+2*t2*tt+t2-3*tt**3-4*tt**2-3*tt-1
                assert V-x-base==num/(2*(1+tt)*(t2*(1+tt)+3*tt+2)),(u,rp,mu)
            assert V-x-base>(-1 if mu==2 else -2),(u,rp,mu)
            cnt+=1
# degenerate cases
for u in range(1,UM):
    if inD(u-1) and not (inD(u) or inD(u+1)):
        q=3*u
        for mu,x in ((2,Q(3,2)),(1,Q(5,2))):
            P,Ph=P5(q,x,mu); assert Ph==0 and P==DS('W4',q)[0]*DS('H5',q+1)[0] and P!=0,u
    if inD(u+2) and not (inD(u) or inD(u+1)):
        q=3*u+1
        for mu,x in ((2,Q(3,2)),(1,Q(5,2))):
            P,Ph=P5(q,x,mu); assert Ph==0 and P==c*DS('W4',q+1)[0]*DS('H5',q)[0] and P!=0,u
print("ok",cnt,"cases", round(time.time()-T0,1),"s")
print("=== Theorem for k=13,14,15, n<400 (mod 2^61-1) ===")
PR=2**61-1
for k in (13,14,15):
    for n in range(1,400):
        A=nmod_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)],PR)
        assert (A.det()!=0)==win(n,-2,k),(k,n)
print("ok", round(time.time()-T0,1),"s")
print("=== case lists, n<300000 ===")
def T5nz(m):
    u,r=divmod(m,3)
    if m==0: return False
    return (inD(u) or inD(u-1) or inD(u+1)) if r==0 else ((inD(u) or inD(u+1)) if r==1 else (inD(u) or inD(u+1) or inD(u+2)))
def G5nz(p):
    q,r=divmod(p,3)
    return (inD(q) or inD(q+1)) if r==0 else (inD(q) or inD(q+1) or inD(q+2))
def ucase(q,orders):
    u,rp=divmod(q,3)
    if inD(u) or inD(u+1): return True
    if rp==2 and inD(u+2): return True
    if 'deg0' in orders and rp==0 and inD(u-1): return win(3*u+1,-2,5) and win(3*u,-1,4)
    if 'deg1' in orders and rp==1 and inD(u+2): return win(3*u+1,-2,5) and win(3*u+2,-1,4)
    return False
for n in range(1,300000):
    q,rho=divmod(n,3)
    if win(n,-2,13):
        if rho==0: assert win(q,-1,4) and (T5nz(q) or win(q,-2,5)),n
        if rho==1: assert win(q,-1,4) and ucase(q,('deg0',)),n
        if rho==2: assert win(q+1,-1,4) and ucase(q,('deg1',)),n
    if win(n,-2,14):
        if rho==0: assert win(q,-1,5) and win(q,-1,4) and (T5nz(q) or win(q,-2,5)),n
        if rho==1: assert win(q,-1,5) and ucase(q,('deg0','deg1')),n
        if rho==2: assert win(q,-1,5) and win(q+1,-1,4) and (T5nz(q+1) or win(q+1,-2,5)),n
    w15=win(n,-2,15)
    if rho<2: assert w15==win(q,-1,5),n
    else: assert w15==(G5nz(q) and T5nz(q+1)),n
print("ok", round(time.time()-T0,1),"s")
print("all checks passed")
