import sys; from lib import *
from fractions import Fraction as Fr
from collections import Counter
b=int(sys.argv[1]); setb(b); M=int(sys.argv[2]); Q=int(sys.argv[3])
cnt=Counter(); ex={}
for m in range(1,M):
  for q in range(1,Q):
    if Phi(m,q)==0: continue
    vs=sig(m,q); s0=sig(m-1,q); s1=sig(m-1,q+1)
    T0=hT(m,q)[1]; T1=hT(m,q+1)[1]
    ok=all(vs>=s for s,T in ((s0,T0),(s1,T1)) if T!=0)
    if ok:
      key=(m%b,q%b, 'vs=1' if vs==1 else 'vs<1')
      cnt[key]+=1; ex.setdefault(key,(m,q,vs,s0,s1,T0!=0,T1!=0))
for k in sorted(cnt): print(k,cnt[k],ex[k])
