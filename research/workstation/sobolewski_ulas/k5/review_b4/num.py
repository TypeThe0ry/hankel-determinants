import flint, sys
from flint import fmpz_mat, fmpq_mat, fmpq
b=4; c=3; MAXN=int(sys.argv[1]) if len(sys.argv)>1 else 140
def s(m):
    r=0
    while m: r+=m%b; m//=b
    return r
def nu(m):
    k=0
    while m%b==0: m//=b; k+=1
    return k
def inD(m):
    if m<0: return False
    while m:
        if m%b not in (0,b-1): return False
        m//=b
    return True
D=[m for m in range(0,4*MAXN) if inD(m)]
def inE(n): return any(inD(n+t) for t in (-2,-1,0,1))
def H(k,n): return fmpq_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)])
def W(n): return fmpq_mat(n,n,[1+nu(i+j+1) for i in range(n) for j in range(n)])
def e(n,i):
    v=fmpq_mat(n,1); v[i,0]=1; return v
def one(n): return fmpq_mat(n,1,[1]*n)
def dot(u,v): return (u.transpose()*v)[0,0]
cache={}
def Qbar(N):
    if N in cache: return cache[N]
    A=H(1,N); B=fmpq_mat(N,3)
    for i in range(N): B[i,0]=1
    B[0,1]=1; B[1,2]=1
    X=A.solve(B)
    Q=B.transpose()*X
    cache[N]=(Q,X)
    return Q,X
def Wnums(q):
    Wq=W(q); y=Wq.solve(e(q,0)); x=Wq.solve(one(q))
    sig=dot(one(q),x); alp=dot(one(q),y); bet=y[0,0]
    return sig,alp,bet,y
def theta(n):
    A=H(1,n); return 1/dot(one(n),A.solve(one(n)))
def mbar(N):
    Q,_=Qbar(N); return Q[1,1]*Q[2,2]-Q[1,2]**2
inDD1=lambda q: inD(q) or inD(q-1)
def aq(q):
    # x^T W_{(q+1)x q}=0, 1^T x=1
    R=fmpq_mat(q+1,q+1)
    for i in range(q+1):
        for j in range(q): R[j,i]=1+nu(i+j+1)
        R[q,i]=1
    rhs=fmpq_mat(q+1,1); rhs[q,0]=1
    x=R.solve(rhs); return x[0,0]
errs=[]
def chk(cond,msg):
    if not cond: errs.append(msg); print('FAIL',msg)
# 1. gamma signs & gambig, mult54
for q in range(1,MAXN//4+1):
    if not inDD1(q): continue
    N=4*q
    sig,alp,bet,y=Wnums(q); gam=bet/c; kap=alp/c
    chk((gam<0)==(q%4==0),f'gamma sign q={q}')
    Q,_=Qbar(N); ph=Q[0,0]
    w=[1,kap,kap]
    for i in range(3):
        for j in range(3):
            exp=ph*w[i]*w[j]+(gam if (i,j)==(2,2) else 0)
            chk(Q[i,j]==exp,f'mult54 Q q={q} {i}{j}')
    chk(mbar(N)==kap**2*ph*gam,f'mbar N={N}')
    if q%4==0:
        chk(-gam>kap**2*ph,f'gambig q={q}')
        qp=q//4; s2,a2,b2,_=Wnums(qp)
        chk(kap**2*ph/(-gam)==1/(3*(1+4*s2)*theta(N)),f'gambig ratio q={q}')
        chk(theta(N)==theta(q)+3-2*sig,f'theta4q q={q}')
    print('q',q,'gamma',gam,'ok')
# 2. msign54
for N in range(4,MAXN+1):
    if not inE(N): continue
    m=mbar(N)
    pred = (N%4==2) or (N%16 in (1,15,4,12))
    chk(m!=0 and (m>0)==pred, f'msign54 N={N} m={float(m)}')
print('msign done')
print('errors',len(errs))
# 3. neigh54 details
def psibar(n):
    Q,_=Qbar(n); return Q[0,1]
for q in range(1,MAXN//4+1):
    if not inDD1(q) or 4*q<8 or 4*q+1>MAXN: continue
    N=4*q; sig,alp,bet,y=Wnums(q); gam=bet/c; kap=alp/c; phN=Qbar(N)[0][0,0]
    for M in (N-1,N+1):
        Q,_=Qbar(M); Pv=Q[0,0]; lam=kap*Pv-Q[0,1]; dl=phN-Pv
        chk(lam>0,f'lam>0 M={M}'); chk(dl>0,f'delta>0 M={M}')
        if Pv>0: chk(lam>=c*kap*Pv,f'lam>=ckP M={M}')
        chk(Q[0,2]==kap*Pv,f'psi\' M={M}')
        chk(Q[2,2]==kap**2*Pv+gam,f'chi\' M={M}')
        chk(Q[1,2]==kap**2*Pv-kap*lam,f'iota M={M}')
        chk(Q[1,1]==kap**2*Pv-2*kap*lam-lam**2/dl,f'chi M={M}')
        m=mbar(M)
        chk(m==kap**2*Pv*gam-kap**2*(Pv+dl)*lam**2/dl-2*gam*kap*lam-gam*lam**2/dl,f'mM formula {M}')
        chk((m>0)==(gam<0) and m!=0,f'neigh sign {M}')
        print('neigh M',M,'P',float(Pv),'lam',float(lam),'mbar',float(m))
# 4. hard54
for q in range(3,MAXN//4):
    if not inD(q) or 4*q+3>MAXN: continue
    N=4*q+2
    if q%4==0: M=4*q+1; qs=q
    else: M=4*q+3; qs=q+1
    sig,alp,bet,y=Wnums(qs); gam=bet/c; kap=alp/c; a=aq(q)
    Np=4*qs; phNp=Qbar(Np)[0][0,0]
    Q,_=Qbar(M); Pv=Q[0,0]; lam=kap*Pv-Q[0,1]; dl=phNp-Pv; L=lam/(kap*Pv)
    QN,_=Qbar(N)
    chk(QN[0,0]==0 and QN[0,1]==-a and QN[0,2]==a,f'hard54 N vals {N}')
    m0=a*kap**2/dl*(a*L**2*Pv+4*a*dl*(L-1)-2*kap*L**2*Pv*(Pv+dl))
    chiM=Q[1,1]; D2=-a-Q[0,1]
    chk(mbar(N)==m0+gam*(chiM-D2**2/Pv),f'hard54 decomp {N}')
    chk(chiM<0,f'chiM<0 {N}'); chk(L>=3,f'L>=3 {N}'); chk(a>fmpq(3,4)*lam,f'a>3/4lam {N}')
    chk(m0>0 and mbar(N)>0,f'hard54 pos {N}')
    print('hard N',N,'L',float(L),'a/lam',float(a/lam),'m0',float(m0),'mbar',float(mbar(N)))
print('errors',len(errs))
# 5. chihat54
def hat(n):
    A=H(3,n); B=fmpq_mat(n,2)
    for i in range(n): B[i,0]=1
    B[0,1]=1
    X=A.solve(B); Q=B.transpose()*X
    return Q[0,0],Q[0,1],Q[1,1]
for q in range(0,MAXN//4):
    if not inD(q): continue
    for case in (1,2):
        if case==1:
            if q<3: continue
            n=4*q-3; npr=4*q-2; qs=q
        else:
            n=4*(q+1)+1; npr=4*(q+1); qs=q+1
        if npr+1>MAXN: continue
        ph,ps,ch=hat(n); php,psp,chp=hat(npr)
        sig,alp,bet,y=Wnums(qs); gam=bet/c; kap=alp/c
        chk(ph==0 and ps<0 and php>0,f'chihat basics n={n}')
        chk(psp==kap*php and chp==gam+kap*psp,f'chihat n\' formulas {npr}')
        chk(ch==gam+ps*(2*kap*php-ps)/php,f'chihat formula {n}')
        chk(ch<0,f'chihat neg {n}')
        Qb,_=Qbar(npr+1)
        chk(ps==Qb[0,1] and php==Qb[0,1]**2/(-Qb[1,1]),f'hat=bar {n}')
        if qs%4:
            p=(qs-1)//4 if qs%4==1 else (qs-3)//4
            a=aq(p); e_=4*qs
            chk(ps==-a,f'psi=-a_p {n}')
            chk(-Qb[1,1]==2*kap*a+a**2*theta(e_),f'-chibar formula {n}')
            chk(theta(e_)==theta(qs)+1,f'theta_e {n}')
            chk(gam<=fmpq(5,3)*a**2,f'gam<=5/3a^2 {n}')
            chk(theta(qs)>fmpq(3,4),f'theta_qs {n}')
            print('chihat n',n,'qs',qs,'gam/a^2',float(gam/a**2),'theta_qs',float(theta(qs)),'chihat',float(ch))
        else:
            print('chihat n',n,'qs',qs,'4|qs chihat',float(ch))
print('errors',len(errs))
