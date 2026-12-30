# check_shift5_b3.py: Proposition Wt (bases 3..9) and Section 11 (shift by five, base 3)
print("=== Part 1: Proposition Wt ===")
import sys, time
from flint import fmpz_mat
T0=time.time()
def mk(b):
    def nu(x):
        k=0
        while x%b==0: x//=b;k+=1
        return k
    def inD(x):
        if x<0: return False
        while x:
            if x%b not in (0,b-1): return False
            x//=b
        return True
    return nu,inD
def bord(A,rows,cols):
    # det [A_{rows x cols} | 1] with rows=cols+1
    return fmpz_mat(rows,rows,[(A(i,j) if j<cols else 1) for i in range(rows) for j in range(rows)]).det()
def DS(f,n):
    if n==0: return 1,0
    A=fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
    d=A.det()
    B=fmpz_mat(n+1,n+1,[(A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return d,-B.det()
def run(b,N):
    nu,inD=mk(b)
    W=lambda i,j:1+nu(i+j+1); W1=lambda i,j:1+nu(i+j+2)
    Q=N//b+3
    D=[DS(W,p) for p in range(Q)]; D1=[DS(W1,p) for p in range(Q)]
    G=[bord(W,p+1,p) for p in range(Q)]; G1=[bord(W1,p+1,p) for p in range(Q)]
    for t in range(1,b):
        for n in range(0,N):
            q,r=divmod(n,b)
            Nt=lambda i,j:nu(i+j+t+1)
            d,s=DS(lambda i,j:Nt(i,j)+1,n)   # D(1), S ; D(c)=D(1)+(c-1)S -> D(0)=d-s, coefficient of c = s
            c0=d-s; c1=s
            def P(x,e): return x**e
            if r==0:
                Dq,Sq=D[q]; Eq,Tq=D1[q]
                f0=P(Dq,b-t)*P(Eq,t); f1=P(Dq,b-t-1)*P(Eq,t-1)*((b-t)*Sq*Eq+t*Dq*Tq)
            elif r==b-t:
                Dq,Sq=D[q+1]; Eq,Tq=D1[q]
                f0=P(Dq,b-t)*P(Eq,t); f1=P(Dq,b-t-1)*P(Eq,t-1)*((b-t)*Sq*Eq+t*Dq*Tq)
            elif t<=b-2 and r==1:
                f0=0; f1=P(D[q][0],b-2-t)*P(D1[q][0],t)*G[q]**2
            elif t<=b-2 and r==b-t-1:
                f0=0; f1=P(D[q+1][0],b-2-t)*P(D1[q][0],t)*G[q]**2
            elif t>=2 and r==b-t+1:
                f0=0; f1=P(D[q+1][0],b-t)*P(D1[q][0],t-2)*G1[q]**2
            elif t>=2 and r==b-1:
                f0=0; f1=P(D[q+1][0],b-t)*P(D1[q+1][0],t-2)*G1[q]**2
            else:
                f0=0; f1=0
            ok = (c0==f0 and c1==f1) or (c0==-f0 and c1==-f1)
            assert ok,(b,t,n,c0,c1,f0,f1)
            pred = (r==0 and (inD(q) or inD(q-1))) or (r==b-t and (inD(q) or inD(q+1))) \
                or (t<=b-2 and r in (1,b-t-1) and inD(q)) or (t>=2 and r in (b-t+1,b-1) and (inD(q) or inD(q+1)))
            assert (d!=0)==pred,(b,t,n)
            if d!=0: assert s*d>=0
            if t<=3: assert (d!=0)==any(inD(n+x) for x in range(-1,t+1)),(b,t,n,'window')
    print('b',b,'N',N,'ok',round(time.time()-T0,1),'s',flush=True)
for b,N in ((3,90),(4,90),(5,80),(6,70),(7,70),(8,60),(9,60)): run(b,N)
print('all checks passed')
print("=== Part 2: base 3, shift 5 ===")
import time
from flint import fmpz_mat, fmpq, nmod_mat
T0=time.time()
b=3;c=2
def nu(x):
    k=0
    while x%b==0: x//=b;k+=1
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
def mat(f,n): return fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
C={}
def DS(name,f,n):
    key=(name,n)
    if key in C: return C[key]
    if n==0: C[key]=(1,0); return C[key]
    A=mat(f,n); d=A.det()
    B=fmpz_mat(n+1,n+1,[(A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    C[key]=(d,-B.det()); return C[key]
def bord(f,p):
    return fmpz_mat(p+1,p+1,[(f(i,j) if j<p else 1) for i in range(p+1) for j in range(p+1)]).det()
def gam(f,p):
    n=p+1;A=mat(f,n)
    return fmpz_mat(n,n,[(1 if j==n-1 else A[i,j]) for i in range(n) for j in range(n)]).det()
W0=lambda i,j:1+nu(i+j+1); W1=lambda i,j:1+nu(i+j+2); W2=lambda i,j:1+nu(i+j+3)
H1=lambda i,j:s(i+j+1); H2=lambda i,j:s(i+j+2); H5=lambda i,j:s(i+j+5)
def sig(name,f,n):
    d,S=DS(name,f,n); return fmpq(S,d)
def th(name,f,n):
    h,T=DS(name,f,n); return fmpq(h,T)
def P1u(u,x):  # Section 10 P^1_u(x) for (H^(1),W), and Phi_u
    d,S=DS('W0',W0,u); e,eS=DS('W0',W0,u+1); g=bord(W0,u)
    hA,TA=DS('H1',H1,u+1); hB,TB=DS('H1',H1,u); gm=gam(H1,u)
    P=d*hA+c*e*hB+((x-1)*d-fmpq(S,c))*TA+c*((x-1)*e-fmpq(eS,c))*TB-2*g*gm
    return P, d*TA+c*e*TB
def Pq(q,x):   # P(x) for (H^(2),W^(1)) at q, and Phi_q
    d,S=DS('W1',W1,q); e,eS=DS('W1',W1,q+1); g=bord(W1,q)
    hA,TA=DS('H2',H2,q+1); hB,TB=DS('H2',H2,q); gm=gam(H2,q)
    P=d*hA+c*e*hB+((x-1)*d-fmpq(S,c))*TA+c*((x-1)*e-fmpq(eS,c))*TB-2*g*gm
    return P, d*TA+c*e*TB
NMAX=130
# 1. residue formulas for det H5
for n in range(1,NMAX):
    q,r=divmod(n,3); h=mat(H5,n).det()
    d2,s2=DS('W2',W2,q)
    if r in (0,2):
        p=q+(r==2); d1,s1=DS('W1',W1,p); hh,TT=DS('H2',H2,p)
        f=c*d2*d1*hh+TT*(c*d2*d1+s2*d1-s1*d2)
    else:
        P,Phi=Pq(q,2); f=d2*c*P+s2*Phi   # c*(D2 P(2) + (S2/c) Phi)
    assert (h==0)==(f==0),(n,'zero pattern')
    if h: 
        rat=fmpq(h,1)/f; assert rat.p in (1,-1) or all(pr==2 for pr in []) , None
        num=abs(int(rat.p)); den=int(rat.q)
        while num%2==0: num//=2
        while den%2==0: den//=2
        assert num==1 and den==1,(n,rat)
print('1 residue formulas ok',round(time.time()-T0),flush=True)
# 2. theta2 formulas
for u in range(1,40):
    if inD(u) or inD(u-1):
        assert th('H2',H2,3*u)==th('H1',H1,u)+1+(sig('W1',W1,u)-sig('W0',W0,u))/2
    if inD(u) or inD(u+1):
        assert th('H2',H2,3*u+2)==th('H1',H1,u+1)+1+(sig('W1',W1,u)-sig('W0',W0,u+1))/2
    if inD(u):
        x=2+sig('W1',W1,u)/2; P,Phi=P1u(u,x)
        assert th('H2',H2,3*u+1)==P/Phi
print('2 theta2 formulas ok',round(time.time()-T0),flush=True)
# 3. q=3u+2 closed form;  4./5. q=3u, 3u+1 sign facts
for u in range(0,28):
    if inD(u) or inD(u+1):
        q=3*u+2; t=2+sig('W2',W2,q)/2; P,Phi=Pq(q,t)
        assert t==fmpq(5,2)
        assert P/Phi==th('H1',H1,u+1)+t-fmpq(3,2)*sig('W0',W0,u+1)
        K=1+2*sig('W0',W0,u+1)+sig('W1',W1,u)
        d1,_=DS('W1',W1,q); hA,TA=DS('H2',H2,q+1)
        assert Phi==d1*TA*(-(sig('W1',W1,u+1)-sig('W1',W1,u))/K)
    if inD(u) and u>=1:
        D,S=DS('W0',W0,u); D1u1,_=DS('W0',W0,u+1); G=bord(W0,u)
        hu,Tu=DS('H1',H1,u); hu1,Tu1=DS('H1',H1,u+1); gm=gam(H1,u)
        dl=fmpq(D1u1,D); g=fmpq(G,D); r=fmpq(Tu1,c*dl*Tu); De=g*g/dl; om=g*gm*Tu
        su=sig('W0',W0,u); su1=sig('W0',W0,u+1); s1u=sig('W1',W1,u)
        for q in (3*u,3*u+1):
            d1,_=DS('W1',W1,q); e1,_=DS('W1',W1,q+1); G1=bord(W1,q)
            hB,TB=DS('H2',H2,q); hA,TA=DS('H2',H2,q+1); g2=gam(H2,q)
            dl1=fmpq(e1,d1); g1=fmpq(G1,d1); r1=fmpq(TA,c*dl1*TB); om1=g1*g2*TB; beta=fmpq(hB,TB)-fmpq(hA,TA)
            if q==3*u:
                K=1+2*su+s1u
                assert dl1==g*g/K and g1==g/K and r1==(r+1)*K/De
                assert dl1>0 and r1<-1 and om1>0 and beta<0
            else:
                K=1+2*su1+s1u
                assert dl1==-(dl*dl)*K/(g*g) and g1==-dl/g and r1==-De*r/((r+1)*K)
                assert dl1<0 and -1<r1<0 and om1>0 and beta>0
            t=2+sig('W2',W2,q)/2; P,Phi=Pq(q,t)
            lam=t-1-sig('W1',W1,q)/2
            assert lam>0 and P/Phi>lam+fmpq(hA,TA)
print('3-5 closed form and sign facts ok',round(time.time()-T0),flush=True)
# 6. theorem for b=3,k=5: det H5_n != 0 iff some e in D with e-5<=n<=e+2 (n>=1), mod-p determinants
pr=2**61-1
def pred(n): return any(inD(e) for e in range(n-2,n+6))
for n in range(1,400):
    d=nmod_mat(n,n,[s(i+j+5) for i in range(n) for j in range(n)],pr).det()
    assert (int(d)!=0)==pred(n),(n,'theorem')
print('6 theorem n<400 ok (mod p)',round(time.time()-T0),flush=True)
print('all checks passed')
