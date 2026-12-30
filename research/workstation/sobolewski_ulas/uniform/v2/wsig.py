# W-level data: D,S,G for t<TM, n<NM ; classify regular pairs by varsigma vs sigma0,sigma1
import flint, sys, json
from fractions import Fraction as Fr
from collections import Counter
def nu3(z):
    v=0
    while z%3==0: z//=3; v+=1
    return v
w=lambda z:1+nu3(z)
TM,NM=int(sys.argv[1]),int(sys.argv[2])
D={};S={};G={}
for t in range(TM):
  for n in range(0,NM+1):
    if n==0: D[t,0]=1;S[t,0]=0
    else:
      M=flint.fmpz_mat(n,n,[w(i+j+t+1) for i in range(n) for j in range(n)]); d=M.det(); D[t,n]=int(d)
      B=flint.fmpz_mat(n+1,n+1,[(w(i+j+t+1) if (i<n and j<n) else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)]); S[t,n]=-int(B.det())
    Gm=flint.fmpz_mat(n+1,n+1,[(w(i+j+t+1) if j<n else 1) for i in range(n+1) for j in range(n+1)]); G[t,n]=int(Gm.det())
sig=lambda t,n: Fr(S[t,n],D[t,n])
C=Counter(); hat=[]
for m in range(1,TM):
  for q in range(1,NM-1):
    d,e=D[m-1,q],D[m-1,q+1]; T0,T1=G[m,q-1],G[m,q]  # T up to powers of c
    if 0 in (d,e,T0,T1,G[m-1,q],D[m,q]): continue
    s0,s1,vs=sig(m-1,q),sig(m-1,q+1),sig(m,q)
    key='lt_max' if vs<max(s0,s1) else 'gt_max'
    if vs<min(s0,s1): key='lt_min'
    C[key]+=1
    if key=='gt_max': hat.append((m,q,str(vs),str(s0),str(s1)))
print(C)
for h in hat[:60]: print(h)
json.dump(hat,open('gtmax_%d_%d.json'%(TM,NM),'w'))
