import sys; from lib import *
from fractions import Fraction as Fr
from collections import Counter
b=int(sys.argv[1]); setb(b); M=int(sys.argv[2]); Q=int(sys.argv[3]); c=b-1
cnt=Counter(); mn={}
for m in range(1,M):
  for q in range(1,Q):
    if Phi(m,q)!=0: continue
    d=DS(m-1,q)[0]; e=DS(m-1,q+1)[0]; Dp=DS(m,q)[0]; T0=hT(m,q)[1]
    if d and e and Dp and T0:
      vs=sig(m,q); key=((m-1)%b,q%b)
      cnt[key]+=1; mn[key]=min(mn.get(key,9),abs(vs-Fr(c,b)))
      if vs==Fr(c,b): print('HIT',m,q)
for k in sorted(cnt): print(k,cnt[k],mn[k])
