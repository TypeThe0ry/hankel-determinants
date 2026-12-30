import sys, json; sys.path.insert(0,'.')
from rc import *
from collections import Counter
M0,M1,QMAX=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def sg(t,n):
    d=D(t,n); return fmpq(S(t,n),d) if d else None
def dec(m):
    a=0
    while m>0 and m%3==0: m//=3; a+=1
    return a,m
def ishat(m,q):
    a,m0=dec(m); b_,q0=dec(q)
    return q>0 and a==b_ and m0%3==2 and q0%3==2
def isB(m,q):
    # bndall (b): m=3^{a+1} m1, q=3^a(3q1+2) or 3^a(3q1+1)
    if q==0: return False
    b_,q0=dec(q); 
    if m%(3**(b_+1)): return False
    return q0%3 in (1,2)
def UU(m,q):
    p=pair(m,q); d,e,T0,T1,Phi=p['d'],p['e'],p['T0'],p['T1'],p['Phi']
    if not(d and e and Phi): return None
    Dl=fmpq(p['S1'],e)-fmpq(p['S0'],d)
    if T0==0: return ('bnd0',Dl,fmpq(0))
    if T1==0: return ('bnd1',fmpq(0),Dl)
    X1=fmpq(d*T1,Phi); return ('reg',X1*Dl,(1-X1)*Dl)
cnt=Counter(); ex={}
def note(k,v):
    cnt[k]+=1
    if k not in ex: ex[k]=v
for m in range(M0,M1+1):
  eps=m%3; j=m//3
  for q in range(0,QMAX+1):
    p=pair(m,q); d,e,T0,T1,Phi,Gq,gq=p['d'],p['e'],p['T0'],p['T1'],p['Phi'],p['G'],p['g']
    cls=(eps,q%3)
    # positivity at minimal x
    if Phi!=0:
        v1=P(m,q,2,1)/Phi; v2=P(m,q,1,2)/Phi
        note(('P/Phi>0 at minimal x', v1>0 and v2>0),(m,q,str(v1),str(v2)))
    if Phi==0:
        pat=tuple(int(x==0) for x in (d,e,T0,T1,Gq))
        known = (e==0 and T1==0 and Gq==0) or (d==0 and T0==0 and Gq==0) or (d and e and T0 and T1 and Gq==0)
        note(('Phi=0 pattern (d,e,T0,T1,G zero flags)',pat,'covered' if known else 'NOT covered'),(m,q))
        if d and e and T0 and T1 and Gq==0:
            note(('Phi=0 G-only class',cls,dec(m)[0]==dec(q)[0] if q else None,'gamma!=0',gq!=0),(m,q))
        continue
    if d==0 or e==0:
        note(('Phi!=0 but d or e zero',(int(d==0),int(e==0)),cls),(m,q))
        continue
    if T0==0 or T1==0:
        de=d*e
        ta = (T0==0 and de>0) or (T1==0 and de<0)
        note(('boundary', 'T0=0' if T0==0 else 'T1=0', 'type(a)' if ta else ('type(b)' if isB(m,q) else 'UNCLASSIFIED')),(m,q))
        continue
    # regular
    X1=fmpq(d*T1,Phi); X2=1-X1; r=X1/X2
    Dl=fmpq(p['S1'],e)-fmpq(p['S0'],d); be=th(m,q)-th(m,q+1)
    U=X1*Dl; Ut=X2*Dl
    s0=fmpq(p['S0'],d); s1=fmpq(p['S1'],e)
    J = (-s0<=Ut<=1) and (-1<=U<=s1)
    hat=ishat(m,q)
    note(('regular J',J,'hat' if hat else cls),(m,q))
    if not hat:
        Mok = r>=0 or (-1<r<0 and be>=0 and (be>0 or Dl<=0)) or (r<-1 and be<=0 and (be<0 or Dl>=0))
        note(('regular nonhat twobounds applicable',Mok,cls,'r>=0' if r>=0 else 'r<0'),(m,q,str(r),str(be),str(Dl)))
        if r<0 and be==0: note(('beta\'=0 with r\'<0',cls),(m,q,str(r),str(Dl)))
    if be==0: note(('regular beta\'=0',cls),(m,q,str(r),str(Dl),str(U),str(Ut)))
    if cls==(1,1): note(('class (1,1) regular r\'',str(r)),(m,q))
    # maps
    u=q//3
    if eps in (1,2) or (eps==0 and j>=1 and q%3==0):
      if eps==0:
        if q%3: continue
        lo=UU(j,u)
        if lo is None: note(('map (0,0) lower not regular/boundary',),(m,q)); continue
        s0l,s1l,ss=sg(j-1,u),sg(j-1,u+1),sg(j,u)
        L0=1+s0l+2*ss; L1=1+s1l+2*ss; Ul,Utl=lo[1],lo[2]
        pred=(Ul/(L1*(L0+Utl)), Utl/(L0*(L0+Utl)))
      else:
        if cls not in ((1,0),(2,0),(1,2),(2,1)): continue
        lo=UU(j+1,u)
        if lo is None: note(('map lower not regular/boundary',cls),(m,q)); continue
        Ul,Utl=lo[1],lo[2]
        if cls==(1,0): k_=1+3*sg(j,u)
        if cls==(2,0): k_=1+2*sg(j,u)+sg(j+1,u)
        if cls==(1,2): k_=1+3*sg(j,u+1)
        if cls==(2,1): k_=1+2*sg(j,u+1)+sg(j+1,u)
        if q%3==0: pred=(1/(k_+Utl), Utl/(k_*(k_+Utl)))
        else: pred=(Ul/(k_*(k_-Ul)), -1/(k_-Ul))
      ok = pred==(U,Ut)
      note(('map',cls,'lower '+lo[0],'beta\'=0' if be==0 else 'beta\'!=0',ok),(m,q,str((U,Ut)),str(pred)))
for k in sorted(cnt,key=str): print(k,cnt[k],'e.g.',ex[k])
