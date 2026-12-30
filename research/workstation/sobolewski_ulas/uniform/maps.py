import os,sys
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,60): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
def sig(t,n):
    d,S=DS('W%d'%t,n); return Q(S,d) if d else None
def UU(m,q):
    Wn='W%d'%(m-1); Hn='H%d'%m
    d,S=DS(Wn,q); e,eS=DS(Wn,q+1); hA,TA=DS(Hn,q+1); hB,TB=DS(Hn,q); G=bord(Wn,q)
    Phi=d*TA+c*e*TB
    if not(d and e and Phi): return None
    return Q(TA*G*G,e*Phi), Q(c*TB*G*G,d*Phi)
from collections import Counter
C=Counter(); bad=[]
for m in range(3,26):
  j,rm=divmod(m,3)
  for q in range(0,40):
    u,rq=divmod(q,3)
    if (rm,rq) not in ((1,0),(1,2),(2,0),(2,1),(0,0)): continue
    up=UU(m,q)
    if up is None or up[0]==0 and up[1]==0: continue
    if rm==0:
        lo=UU(j,u); s0=sig(j-1,u); s1=sig(j-1,u+1); ss=sig(j,u)
        if lo is None or None in (s0,s1,ss): continue
        L0=1+s0+2*ss; L1=1+s1+2*ss; U,Ut=lo
        if L0+Ut==0: continue
        pred=(U/(L1*(L0+Ut)), Ut/(L0*(L0+Ut)))
    else:
        lo=UU(j+1,u)
        if lo is None: continue
        U,Ut=lo
        if (rm,rq)==(1,0): A=1+3*sig(j,u); pred=(1/(A+Ut), Ut/(A*(A+Ut))) if A+Ut else None
        if (rm,rq)==(1,2):
            sg=sig(j,u+1)
            if sg is None: continue
            A=1+3*sg; pred=(U/(A*(A-U)), -1/(A-U))
        if (rm,rq)==(2,0):
            a_,b_=sig(j,u),sig(j+1,u)
            if None in (a_,b_): continue
            K0=1+2*a_+b_; pred=(1/(K0+Ut), Ut/(K0*(K0+Ut)))
        if (rm,rq)==(2,1):
            a_,b_=sig(j,u+1),sig(j+1,u)
            if None in (a_,b_): continue
            K=1+2*a_+b_; pred=(U/(K*(K-U)), -1/(K-U))
    ok = pred is not None and pred==up
    C[(rm,rq),ok]+=1
    if not ok and len(bad)<12: bad.append((m,q,[str(x) for x in up],[str(x) for x in pred] if pred else None))
print(C); print(bad)
