# Fresh numerical checks of allk2.tex (b=3, c=2). Data from comp.py.
import pickle, sys
from fractions import Fraction as F
R=pickle.load(open(sys.argv[1] if len(sys.argv)>1 else '/data/scratch/review_allk2_data.pkl','rb'))
c=2
WD={t:R['W'][t][0] for t in R['W']}; WS={t:R['W'][t][1] for t in R['W']}; WG={t:R['W'][t][2] for t in R['W']}
Hh={k:R['H'][k][0] for k in R['H']}; HT={k:R['H'][k][1] for k in R['H']}; Hg={k:R['H'][k][2] for k in R['H']}
KM=max(Hh); NM=len(Hh[0])-1
def sig(t,n): return F(WS[t][n],WD[t][n])
def inI(x,l,kind):
    L=3**(l-1); r=x%(3**l)
    lo,hi={'D':(L+1,2*L-1),'G':(L,2*L-1),'T':(L+1,2*L),'H':(L+2,2*L-1)}[kind]
    return lo<=r<=hi
def pr(a,b,kind): return any(inI(a,l,kind) and inI(b,l,kind) for l in range(1,9))
errs=[]
def err(*a):
    errs.append(a)
    if len(errs)<30: print('ERR',*a)
cnt={}
def inc(k): cnt[k]=cnt.get(k,0)+1
# ---------- 1. main theorem, k<=40, n<=90 (and the full range) ----------
for k in range(0,KM+1):
    for n in range(1,NM+1):
        if (n,k)==(1,0): continue
        z = Hh[k][n]==0
        if z != pr(n,n+k,'H'): err('main',k,n)
        if k<=40 and n<=90: inc('main k<=40,n<=90')
        inc('main full')
        if k>=1 and HT[k][n]!=0:
            if not F(Hh[k][n],HT[k][n])>0: err('theta',k,n)
            inc('theta>0')
# zero sets of D,G,T (sanity; other referee's scope)
for t in WD:
    for n in range(1,len(WD[t])-1):
        if (WD[t][n]==0)!=pr(n,n+t,'D'): err('zerosD',t,n)
        if (WG[t][n]==0)!=pr(n,n+t,'G'): err('zerosG',t,n)
        if WD[t][n]==0 and WS[t][n]!=0: err('D0S',t,n)
for k in range(1,KM+1):
    for n in range(1,NM+1):
        if (HT[k][n]==0)!=pr(n,n+k,'T'): err('zerosT',k,n)
# ---------- sigvals ----------
for t in WD:
    s_,tau=divmod(t,3)
    for n in range(1,len(WD[t])-1):
        if WD[t][n]==0: continue
        q,rho=divmod(n,3); sg=sig(t,n)
        if (tau,rho) in [(0,1),(0,2),(1,1),(2,2)]:
            if sg!=1: err('sig1',t,n,sg)
        else:
            if not (0<=sg<=F(3,4)): err('sig34',t,n,sg)
        inc('sigvals')
# ---------- pair of level m ----------
def P(m,mu,q,x):
    d=WD[m-1][q]; e=WD[m-1][q+1]; G=WG[m-1][q]
    h0,h1=Hh[m][q],Hh[m][q+1]; T0,T1=HT[m][q],HT[m][q+1]; g=Hg[m][q]
    return (d*h1+c*e*h0+((x+2*mu-3)*d-F(mu*mu,c)*WS[m-1][q])*T1
            +c*((x+2*mu-3)*e-F(mu*mu,c)*WS[m-1][q+1])*T0-2*mu*G*g)
MMAX=int(sys.argv[2]) if len(sys.argv)>2 else 20; QMAX=int(sys.argv[3]) if len(sys.argv)>3 else 40
minmargin={}
for m in range(1,MMAX+1):
    for q in range(0,QMAX+1):
        d=WD[m-1][q]; e=WD[m-1][q+1]; G=WG[m-1][q]; Dp=WD[m][q]; Sp=WS[m][q]
        h0,h1=Hh[m][q],Hh[m][q+1]; T0,T1=HT[m][q],HT[m][q+1]; g=Hg[m][q]
        Phi=d*T1+c*e*T0
        if Phi!=c**q*G*Dp: err('pair1',m,q)
        if WS[m-1][q]*T1+c*WS[m-1][q+1]*T0!=c**q*G*Sp: err('pair2',m,q)
        for mu in (1,2):
            kap=F(6*mu-mu*mu,c)
            for x in (0,1,F(7,3)):
                if P(m,mu,q,x)!=d*h1+c*e*h0+c**q*G*((x-3)*Dp+kap*Sp): err('pair3',m,q,mu,x)
        inc('pair identities')
        if Phi!=0:
            inc('Phi!=0')
            if 0 in (d,e,G,Dp): err('Fform nz',m,q)
            s0,s1,vs=sig(m-1,q),sig(m-1,q+1),sig(m,q)
            if s0==s1: err('s0=s1',m,q)
            if d*T1*(s1-s0)!=Phi*(s1-vs) or c*e*T0*(s1-s0)!=Phi*(vs-s0): err('Fform eqs',m,q)
            if (T0==0)!=(vs==s0) or (T1==0)!=(vs==s1): err('Fform Ti',m,q)
            for i,(hi,Ti,si) in enumerate([(h0,T0,s0),(h1,T1,s1)]):
                if Ti==0: continue
                for mu in (1,2):
                    kap=F(6*mu-mu*mu,c)
                    for x in (0,F(5,2)):
                        rhs=x-3+kap*vs+F(hi,Ti)+c*(1-F(3,c)*vs)**2/(si-vs)
                        if F(P(m,mu,q,x))/Phi!=rhs: err('Fform closed',m,q,i,mu,x)
            vals=[F(P(m,2,q,1+s0/2))/Phi,F(P(m,2,q,1+s1/2))/Phi,F(P(m,1,q,2+vs/2))/Phi]
            for v,lab in zip(vals,['mu2s0','mu2s1','mu1']):
                if not v>0: err('posall',m,q,lab,v)
                minmargin[lab]=min(minmargin.get(lab,99),v)
            # case 2 / residues
            if q>=1 and vs>=max(s0,s1):
                inc('case2')
                a=0; mm,qq=m,q
                while mm%3==0 and qq%3==0: mm//=3; qq//=3; a+=1
                if (mm%3,qq%3) not in [(2,2),(0,1),(0,2)]: err('residues form',m,q)
        else:
            inc('Phi=0')
            for mu in (1,2):
                for x in (0,3):
                    if P(m,mu,q,x)!=d*h1+c*e*h0: err('phizero1',m,q)
            if d and e and Dp and T0:
                inc('Phi=0 & d,e,D\',T0!=0')
                vs=sig(m,q)
                if P(m,1,q,0)!=F(-d*g*g,T0) or g==0: err('phizero2',m,q)
                if not vs>F(2,3): err('phizero vs',m,q,vs)
                tt,rr=(m-1)%3,q%3
                if (tt,rr) not in [(0,1),(2,0)]: err('phizero case',m,q,tt,rr)
# ---------- structural lemmas on actual determinants ----------
def chk_pair(lab,h,T,hf,Tf):
    # h == s*hf and T == s*Tf for a common sign s
    if abs(h)!=abs(hf) or abs(T)!=abs(Tf): err(lab,'abs',h,hf,T,Tf); return
    if hf!=0:
        s=1 if h==hf else -1
        if T!=s*Tf: err(lab,'sign',h,hf,T,Tf)
    inc(lab)
for k in range(1,KM+1):
    j,tau=divmod(k,3)
    for n in range(1,NM+1):
        q,rho=divmod(n,3)
        h,T=Hh[k][n],HT[k][n]
        if tau==0:
            if j==0: continue
            if rho in (0,1):
                u=q; n0=q+rho; Dj=WD[j][u]; eps=(-1)**u
                hf=eps*c**(2*u)*(Dj*Dj*Hh[j][n0]+F(3,c)*Dj*WS[j][u]*HT[j][n0]); Tf=eps*c**(2*u)*Dj*Dj*HT[j][n0]
                if h!=hf or T!=Tf: err('tri(a)',k,n)
                inc('tri(a) exact sign')
            else:
                if abs(h)!=c**(2*q)*abs(HT[j][q+1])*WG[j][q]**2 or T!=0: err('tri(b)',k,n)
                inc('tri(b)')
        elif tau==1:
            if rho==0:
                Dj=WD[j][q]
                if Dj==0: continue
                lam=2-F(3,2)*sig(j,q)
                chk_pair('red7 3q',h,T,c**(2*q)*Dj**2*(Hh[j+1][q]+lam*HT[j+1][q]),c**(2*q)*Dj**2*HT[j+1][q])
            elif rho==1:
                Dj=WD[j][q]
                if Dj==0 or q+1>QMAX+60: continue
                Phi=WD[j][q]*HT[j+1][q+1]+c*WD[j][q+1]*HT[j+1][q]
                chk_pair('red7 3q+1',h,T,c**(2*q)*Dj*P(j+1,2,q,1+sig(j,q)/2),c**(2*q)*Dj*Phi)
            else:
                Dj=WD[j][q+1]
                if Dj==0: continue
                Phi=WD[j][q]*HT[j+1][q+1]+c*WD[j][q+1]*HT[j+1][q]
                chk_pair('red7 3q+2',h,T,c**(2*q+1)*Dj*P(j+1,2,q,1+sig(j,q+1)/2),c**(2*q+1)*Dj*Phi)
        else:
            if rho==0:
                A,B=WD[j+1][q],WD[j][q]
                if A==0 or B==0: continue
                lam=1+F(1,2)*(sig(j+1,q)-sig(j,q))
                chk_pair('red8 3p',h,T,c**(2*q)*A*B*(Hh[j+1][q]+lam*HT[j+1][q]),c**(2*q)*A*B*HT[j+1][q])
            elif rho==1:
                A=WD[j+1][q]
                if A==0: continue
                Phi=WD[j][q]*HT[j+1][q+1]+c*WD[j][q+1]*HT[j+1][q]
                chk_pair('red8 3q+1',h,T,c**(2*q)*A*P(j+1,1,q,2+sig(j+1,q)/2),c**(2*q)*A*Phi)
            else:
                A,B=WD[j+1][q],WD[j][q+1]
                if A==0 or B==0: continue
                lam=1+F(1,2)*(sig(j+1,q)-sig(j,q+1))
                chk_pair('red8 3q+2',h,T,c**(2*q+1)*A*B*(Hh[j+1][q+1]+lam*HT[j+1][q+1]),c**(2*q+1)*A*B*HT[j+1][q+1])
print('ranges: KMAX',KM,'NMAX',NM,'pair m<=',MMAX,'q<=',QMAX)
for k_ in sorted(cnt): print(' ',k_,cnt[k_])
print('min P/Phi margins',{k_:float(v) for k_,v in minmargin.items()})
print('ERRORS',len(errs))
