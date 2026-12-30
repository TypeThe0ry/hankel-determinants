# guard.py M1 M2 QM : classify every needed, predicted-nonzero (m,q,mu) into the five types and verify each exactly.
import os,sys,json
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,80): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,80): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
def win(n,a,b2): return any(inD(e) for e in range(n+a,n+b2+1))
def inG(m,l): return 3**(l-1)+2<=m%3**l<=3**l-3**(l-1)-1
def cz(n,k): return any(inG(n,l) and inG(n+k,l) for l in range(1,16))
def v3(n):
    aa=0
    while n and n%3==0: n//=3;aa+=1
    return aa,n
SA=[Q(1)];CA=[Q(-5,2)]
for i in range(8):
    SA.append(3*SA[-1]/(1+3*SA[-1])); CA.append(CA[-1]+Q(3,2)*SA[i]+Q(2,(3**(i+1)-1)*(3**(i+2)-1)))
def th(k,n):
    h,T=DS('H%d'%k,n); return Q(h,T) if T else None
def sg(t,n):
    d,S=DS('W%d'%t,n); return Q(S,d) if d else None
M1,M2,QM=map(int,sys.argv[1:4])
from collections import Counter
C=Counter(); bad=[]
for m in range(M1,M2+1):
  j=m-1; Wn='W%d'%j; Hn='H%d'%m
  for q in range(0,QM):
    mus=[]
    if (win(3*q+1,-2,3*j+1) or win(3*q+2,-2,3*j+1)) and not (cz(3*q+1,3*j+1) and cz(3*q+2,3*j+1)): mus.append((2,1))
    if win(3*q+1,-2,3*j+2) and not cz(3*q+1,3*j+2): mus.append((1,2))
    if not mus: continue
    d,S=DS(Wn,q); e,eS=DS(Wn,q+1); G=bord(Wn,q); hA,TA=DS(Hn,q+1); hB,TB=DS(Hn,q); gm=bord(Hn,q)
    Phi=d*TA+c*e*TB
    a_,m0=v3(m); b_,q0=v3(q) if q else (99,0)
    hat = q>0 and a_==b_ and m0%3==2 and q0%3==2
    for mu,x in mus:
        P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
        key=None; ok=None
        if Phi==0:
            if G==0 and d and e and TA and TB: key='Phi0-Z'; ok = (gm!=0) and P==-Q(d*gm*gm,TB)
            else: key='Phi0-lower'; ok = P!=0
        elif not(TA and TB):
            if (TB==0 and d*e>0) or (TA==0 and d*e<0) or not(d and e): key='bnd-square'; ok = P/Phi>0
            else:
                aa=0; mb,qb=m,q
                while mb%9==0 and qb%3==0 and qb>0: mb//=3; qb//=3; aa+=1
                if mb%3 or qb%3==0: key='bnd-UNCLASSIFIED'; ok=False
                else:
                    m1=mb//3; q1=qb//3; iA=q1+1 if qb%3==2 else q1
                    Th=th(m1,q1+1); A=sg(m1,iA); B=sg(m1-1,q1+1)
                    if None in (Th,A,B): key='bnd-lowdeg'; ok=P/Phi>0
                    else:
                        key='bnd-closed'; pred=x+Th+A/2-B/2-SA[aa]/2*mu*mu+3*SA[aa]*mu+CA[aa]-1; ok = (Q(P,Phi)==pred)
        elif hat:
            jj=(m0-2)//3; u=(q0-2)//3; Th=th(jj+1,u+1); s_=sg(jj,u+1)
            if None in (Th,s_): key='hat-lowdeg'; ok=P/Phi>0
            else: key='hat-closed'; ok = Q(P,Phi)==x+Th-Q(3,2)*s_-SA[a_]/2*mu*mu+3*SA[a_]*mu+CA[a_]
        else:
            U=Q(TA*G*G,e*Phi); Ut=Q(c*TB*G*G,d*Phi); rp=Q(d*TA,c*e*TB); bp=Q(hB,TB)-Q(hA,TA)
            J=(-Q(S,d)<=Ut<=1) and (-1<=U<=Q(eS,e))
            if rp>=0: key='convex'; ok = J and P/Phi>0
            else: key='nonconvex-M'; ok = J and ((rp+1)*bp>=0) and P/Phi>0
        C[key,ok]+=1
        if not ok: bad.append((m,q,mu,key))
print(dict(C)); print('BAD',bad[:20]); sys.stdout.flush()
