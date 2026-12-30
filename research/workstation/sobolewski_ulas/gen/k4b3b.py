# b=3, shift 4: check every ingredient of the plan
from flint import fmpq_mat, fmpz_mat
from fractions import Fraction as Fr
F=lambda x: Fr(int(x.p),int(x.q)); b=3; c=2; NM=124
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    k=1
    while m%b==0: m//=b; k+=1
    return k
def inD(n):
    if n<0: return False
    while n:
        if n%b==1: return False
        n//=b
    return True
col=lambda v: fmpq_mat(len(v),1,v)
def Wi(q): return fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)]).inv()
def gw(q):
    I=Wi(q); return sum(F(I[i,j]) for i in range(q) for j in range(q)), sum(F(I[0,j]) for j in range(q)), F(I[0,0])
def kern0(q):
    if q==0: return Fr(1)
    M=fmpq_mat(q+1,q+1,[w(i+j+1) if j<q else 1 for i in range(q+1) for j in range(q+1)])
    return F(M.transpose().solve(col([0]*q+[1]))[0,0])
G={}
for N in range(2,NM+1):
    if not any(inD(N-t) for t in (0,1,2)): continue
    M=fmpq_mat(N,N,[s(i+j) for i in range(N) for j in range(N)]); I=M.inv(); u=M.solve(col([1]*N))
    G[N]=(sum(F(u[i,0]) for i in range(N)),F(u[0,0]),F(u[1,0]),F(I[0,0]),F(I[0,1]),F(I[1,1]))
mm=lambda N: G[N][3]*G[N][5]-G[N][4]**2
n1=n2=n3=0
for N in sorted(G):
    if N<3: continue
    phi,psi,psi1,chi,io,chi1=G[N]; m=mm(N); q,r=divmod(N,3)
    assert chi<0
    assert (m<0)==(N%9 in (3,4,6,7)) and m!=0, ('rule',N)
    if r<2:
        sg,al,be=gw(q); kap=al/2
        assert psi1==kap*phi and io==kap*psi and chi1==kap*kap*phi+be/2 and m==kap*kap*(phi*chi-psi*psi)+chi*be/2, ('easy',N)
        assert (be>0)==(q%3!=0)
        if q%3==0:
            S=1+3*gw(q//3)[0]; assert S>3
            assert psi*psi<(-chi)*(2*S-phi), ('ineq',N)
            if phi==0: assert -chi>psi*psi/2, ('step2',N)
            else:
                eta=1/phi; mu=psi/phi; xi=chi-psi*psi/phi
                assert mu*mu<=Fr(9,10)*(-xi*eta) and eta>Fr(5,2), ('margin',N)
        n1+=1
    else:
        assert inD(q) and phi==0
        a=kern0(q); assert psi==-a and psi1==a
        qs=q if q%3==0 else q+1; M=3*q+1 if q%3==0 else 3*(q+1)
        if M not in G: continue
        f,p0,p1,ch,_,_=G[M]; eta=1/f; mu=p0/f; xi=ch-p0*p0/f; sg,al,be=gw(qs); kap=al/2
        Fv=a*(xi*(2*kap-a*eta)-a*(mu+kap)**2)
        assert be<0 and m==Fv+(be/2)*(ch-(a+p0)**2/f), ('hard',N)
        assert Fv>0 and -mu>=2*kap and a*eta>=Fr(4,3)*(-mu) and eta>Fr(5,2), ('hardineq',N,float(Fv))
        assert -mu<a+al and (al<=a/2 if qs==q else al<a/6), ('mubound',N)
        n2+=1
# shift-two side
def H2(n): return fmpq_mat(n,n,[s(i+j+2) for i in range(n) for j in range(n)])
def t2(n):
    M=H2(n); I=M.inv(); u=M.solve(col([1]*n)); return sum(F(u[i,0]) for i in range(n)),F(u[0,0]),F(I[0,0])
for q in range(0,NM//3-1):
    if not inD(q): continue
    for kind in ('alpha','beta'):
        if kind=='alpha':
            if q<1: continue
            n=3*q-2; n_=3*q-1; qq=q
        else:
            n=3*(q+1)+1; n_=3*(q+1); qq=q+1
        if n_+1 not in G: continue
        f,p,x=t2(n); f_,p_,x_=t2(n_); sg,al,be=gw(qq); kap=al/2
        assert f==0 and p<0, (kind,q)
        assert f_>0 and p_==kap*f_ and x_==kap*kap*f_+be/2, ('tildec',kind,q)
        assert x_==mm(n_+1)/G[n_+1][3] and f_==G[n_+1][0]-G[n_+1][1]**2/G[n_+1][3]
        assert x==x_-(p-p_)**2/f_ and x<0, ('chit',kind,q)
        if mm(n_+1)<0:
            a=-p; assert be>0 and sg==1 and al==a and a*a/f_==-G[n_+1][3], ('ident',kind,q)
            base=q if kind=='alpha' else q+2
            assert x==-( -G[base][3]+a*a/2 ) if base in G else True, ('final',kind,q)
        n3+=1
# theorem
good=[n for n in range(NM+8) if any(inD(e) for e in range(n-2,n+5))]
for n in range(NM-2):
    d=fmpz_mat(n,n,[s(i+j+4) for i in range(n) for j in range(n)]).det() if n else 1
    assert (d!=0)==(n in good), ('T',n)
print('b=3 all ok: easy orders %d, hard orders %d, shift-two orders %d'%(n1,n2,n3))
