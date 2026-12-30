exec(open('wsig.py').read().split('sig=lambda')[0])
sig=lambda t,n: Fr(S[t,n],D[t,n])
from collections import Counter
C=Counter(); L=[]
for m in range(1,TM):
  for q in range(1,NM-1):
    if G[m-1,q]==0 or D[m,q]==0: continue   # Phi=0
    d,e=D[m-1,q],D[m-1,q+1]; T0,T1=G[m,q-1],G[m,q]
    assert d!=0 and e!=0
    if T0!=0 and T1!=0: continue
    vs=sig(m,q); s0,s1=sig(m-1,q),sig(m-1,q+1)
    if T1==0: assert vs==s1; bad = vs>s0; typ='T1'
    else: assert vs==s0; bad = vs>s1; typ='T0'
    C[(typ,bad)]+=1
    if bad: L.append((typ,m,q,m%9,q%9,str(vs),str(s0),str(s1)))
print(C)
print(Counter((x[0],x[1]%3,x[2]%3) for x in L))
for x in L[:40]: print(x)
