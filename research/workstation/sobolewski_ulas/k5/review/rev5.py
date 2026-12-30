import sys, time
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpz_mat, fmpq
def F(x): return Fr(int(x.p), int(x.q))
b=int(sys.argv[1]); NT=int(sys.argv[2]); NM=int(sys.argv[3])
c=b-1
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def inD(n):
    if n<0: return False
    while n:
        if n%b not in (0,c): return False
        n//=b
    return True
def w(m):
    k=1
    while m%b==0: m//=b; k+=1
    return k
S=[s(m) for m in range(3*max(NT,NM)+300)]
def H(k,n,q=False):
    L=[S[i+j+k] for i in range(n) for j in range(n)]
    return fmpq_mat(n,n,L) if q else fmpz_mat(n,n,L)
def det(k,n): return int(H(k,n).det()) if n else 1
fails=[]
def chk(cond,msg):
    if not cond: fails.append(msg); print('FAIL',msg)
# Theorem fivethm
t0=time.time()
for n in range(1,NT+1):
    d5=det(5,n)
    inany=any(inD(m) for m in range(n-2,n+6))
    mid=any(inD(m) for m in range(n,n+4))
    pred_zero=(not inany) or ((n+2)%b==0 and mid)
    chk((d5==0)==pred_zero,f'thm zero n={n}')
    if mid and (n+2)%b!=0:
        h=det(1,n+2)
        same=(n%b==0 or n%b==b-4)
        chk((d5*h>0)==same,f'thm sign n={n}')
    # conjecture G_l
    def inG(m):
        l=1
        while b**(l-1)<=m+b:
            r=m%(b**l)
            if b**(l-1)+2<=r<=b**l-b**(l-1)-1: return True
            l+=1
        return False
    conj=any((lambda l: (b**(l-1)+2<=n%(b**l)<=b**l-b**(l-1)-1) and (b**(l-1)+2<=(n+5)%(b**l)<=b**l-b**(l-1)-1))(l) for l in range(1,8))
    chk((d5==0)==conj,f'conj n={n}')
print('theorem part done',time.time()-t0)
# corank check small
for n in range(1,min(NT,80)+1):
    r=n-H(5,n).rank()
    # distance to nearest nonsingular order
    dist=0
    while True:
        if any(m>=0 and (det(5,m)!=0) for m in (n-dist,n+dist)): break
        dist+=1
    chk(r==dist,f'corank n={n}')
# Q matrices for H^(1)
cache={}
def Q(N):
    if N in cache: return cache[N]
    A=H(1,N,True)
    R=fmpq_mat(N,3,[ (1 if j==0 else (1 if (j==1 and i==0) or (j==2 and i==1) else 0)) for i in range(N) for j in range(3)])
    X=A.solve(R)
    v=[[F(X[i,j]) for j in range(3)] for i in range(N)]
    one=[sum(v[i][j] for i in range(N)) for j in range(3)]
    Qm=[[one[0],one[1],one[2]],[v[0][0],v[0][1],v[0][2]],[v[1][0],v[1][1],v[1][2]]]
    cache[N]=(Qm,v)
    return cache[N]
def mbar(N): Qm=Q(N)[0]; return Qm[1][1]*Qm[2][2]-Qm[1][2]**2
inE=lambda n: n>=0 and any(inD(m) for m in range(n-2,n+2))
hh={}
def h(n):
    if n not in hh: hh[n]=det(1,n)
    return hh[n]
def Wq(q): return fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)])
def alpha(q): return F(Wq(q).solve(fmpq_mat(q,1,[1]*q))[0,0])
def zeta(q):
    X=Wq(q).solve(fmpq_mat(q,1,[1]+[0]*(q-1))); return [-F(X[i,0])/c for i in range(q)]
def aq(q):
    if q==0: return Fr(1)
    M=fmpq_mat(q+1,q+1,[w(i+j+1) if j<q else 1 for i in range(q+1) for j in range(q+1)])
    X=M.transpose().solve(fmpq_mat(q+1,1,[0]*q+[1])); return F(X[0,0])
# jac5
for N in range(2,NM+1):
    if inE(N) and N-2<=NT:
        chk(Fr(det(5,N-2))==mbar(N)*h(N),f'jac5 N={N}')
# mult5, neigh5
Ds=[q for q in range(1,NM//b+2) if inD(q) or inD(q-1)]
for q in Ds:
    N=b*q
    if N+1>NM: continue
    kap=alpha(q)/c
    Qm,v=Q(N); phi=Qm[0][0]
    wv=[1,kap,kap]
    chk(all(Qm[i][j]==phi*wv[i]*wv[j] for i in range(3) for j in range(3)) and phi>0,f'mult5 q={q}')
    z=zeta(q)
    xp=[Fr(0)]*N; x=[Fr(0)]*N
    for j in range(q):
        xp[b*j+b-2]=-z[j]; xp[b*j+b-1]=z[j]; x[b*j+b-3]=-z[j]; x[b*j+b-2]=z[j]
    G1=[v[i][0] for i in range(N)]
    chk(all(v[i][1]==xp[i]+kap*G1[i] and v[i][2]==x[i]+kap*G1[i] for i in range(N)),f'mult5 vectors q={q}')
    for M in (N-1,N+1):
        QM,_=Q(M)
        Dl=[[QM[i][j]-phi*wv[i]*wv[j] for j in range(3)] for i in range(3)]
        # Dl = eps * y y^T, y=(k1, k1 kap + t, k1 kap)
        # rank one check
        r1=all(Dl[i][j]*Dl[k][l]==Dl[i][l]*Dl[k][j] for i in range(3) for j in range(3) for k in range(3) for l in range(3))
        if M==N+1: eps=Fr(h(N),h(N+1)); 
        else: eps=-Fr(h(N-1),h(N))
        # y^2 entries / eps
        y2=[[Dl[i][j]/eps for j in range(3)] for i in range(3)]
        # determine y up to sign: y1 = k1
        # third coordinate = kap*first
        ok3= y2[2][2]==kap**2*y2[0][0] and y2[0][2]==kap*y2[0][0]
        # t^2 = y2[1][1]-2kap y2[0][1]+kap^2 y2[0][0]
        t2=y2[1][1]-2*kap*y2[0][1]+kap**2*y2[0][0]
        if M==N+1:
            vv=[w(q+j+1) for j in range(q)]
            Wi=Wq(q).solve(fmpq_mat(q,1,[1]+[0]*(q-1)))
            tpred=-sum(vv[j]*F(Wi[j,0]) for j in range(q))
        else:
            tpred=Fr(h(N),h(N-1))*z[q-1]
        chk(r1 and ok3 and t2==tpred**2 and t2!=0,f'QM q={q} M={M}')
        chk((h(N+1)*h(N)<0) and (h(N)*h(N-1)>0),f'signs q={q}')
        chk(mbar(M)<0 and mbar(M)==eps*phi*kap**2*t2,f'mbarM q={q} M={M}')
# hard5 and need5
qs=[q for q in range(0,NM//b+1) if inD(q)]
for q in qs:
    for case in (1,2):
        if case==1:
            if q==0: continue
            N,M,qs_=b*q+2,b*q+1,q
        else:
            N,M,qs_=b*q+b-2,b*q+b-1,q+1
        Np=b*qs_
        if max(N,M,Np+1)>NM: continue
        a=aq(q); kap=alpha(qs_)/c
        QN,_=Q(N); QM,_=Q(M); QNp,_=Q(Np)
        chk(QN[0][0]==0 and QN[0][1]==-a and QN[0][2]==a,f'hard5 phi,psi q={q} c{case}')
        P=QM[0][0]; lam=kap*P-QM[0][1]; dl=QNp[0][0]-P
        mN=mbar(N)
        if q>=1:
            L=lam/(kap*P)
            form=a*kap**2/dl*(a*L**2*P+4*a*dl*(L-1)-2*kap*L**2*P*(P+dl))
            chk(dl>0 and lam>0,f'hard5 signs q={q}')
            chk(mN==form,f'mN5b q={q} c{case}')
            chk(L>=c,f'L>=c q={q}')
            chk(a>Fr(2,3)*lam,f'need5 q={q} c{case}')
            print(f'q={q} case{case} N={N}: L={float(L):.4f} a/lam={float(a/lam):.4f} mbar={float(mN):.4g}')
        else:
            chk(mN==Fr(1,c)*(Fr(b,2)-Fr(6,c)),f'q=0 value')
        chk(mN>0,f'hard5 positive q={q} c{case}')
# msign5
for N in range(3,NM+1):
    if not inE(N): continue
    m=mbar(N); r=N%b
    if r==0: chk(m==0,f'msign N={N}')
    elif r in (1,b-1): chk(m<0,f'msign N={N}')
    elif r in (2,b-2): chk(m>0,f'msign N={N}')
    else: chk(False,f'msign residue N={N}')
# hat5 (d), chihat5
def Q3(n):
    A=H(3,n,True)
    X=A.solve(fmpq_mat(n,2,[1 if j==0 else (1 if i==0 else 0) for i in range(n) for j in range(2)]))
    phi=sum(F(X[i,0]) for i in range(n)); psi=F(X[0,0]); chi=F(X[0,1])
    return phi,psi,chi
cnt=0
for q in qs:
    cands=[]
    if q>=1: cands.append(('d1',b*q-3,b*q-2))
    cands.append(('d2',b*(q+1)+1,b*(q+1)))
    if b>=6 and q>=1: cands.append(('d3',b*q+2,b*q+1))
    if b>=6: cands.append(('d4',b*q+b-4,b*q+b-3))
    for tag,n,n1 in cands:
        if max(n,n1)+1>NM: continue
        phi,psi,chi=Q3(n)
        chk(phi==0 and psi<0 and chi<0,f'hat5d/chihat5 {tag} q={q} n={n}')
        p1,s1,c1=Q3(n1)
        Qn1=Q(n1+1)[0]
        chk(p1==Qn1[0][0]-Qn1[0][1]**2/Qn1[1][1] and c1==mbar(n1+1)/Qn1[1][1] and p1>0,f'hat5b {tag} q={q}')
        chk(Fr(det(5,n-1),det(3,n))==chi,f'chihat def n={n}')
        cnt+=1
# hat5(c)
for q in Ds:
    for n in (b*q-2,b*q-1,b*q):
        if n+1>NM: continue
        if det(3,n)==0: continue
        p,ps,ch=Q3(n); al=alpha(q)
        chk(ps==al/c*p and ch==al/c*ps,f'hat5c q={q} n={n}')
print(f'b={b} NT={NT} NM={NM}: failures={len(fails)} hatcases={cnt}', fails[:10])
