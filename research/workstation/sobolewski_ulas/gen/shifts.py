# Shifted Hankel matrices [s_b(i+j+k)]_{i,j<n}: compare the singular set with the "block" prediction
#   singular  iff  d+3 <= n <= e-1-k  for consecutive d<e in D_b   (prediction P1)
import sys
from flint import nmod_mat
p=(1<<61)-1
def sd(n,b):
    s=0
    while n: s+=n%b; n//=b
    return s
b=int(sys.argv[1]); NM=int(sys.argv[2]); KM=int(sys.argv[3])
D=[0]
while len(D)<512: D=sorted(set([d*b for d in D]+[d*b+b-1 for d in D]))
def iv(L):
    out=[]
    for n in L:
        if out and out[-1][1]==n-1: out[-1][1]=n
        else: out.append([n,n])
    return out
for k in range(0,KM+1):
    sing=[n for n in range(1,NM+1) if nmod_mat(n,n,[sd(i+j+k,b)%p for i in range(n) for j in range(n)],p).rank()<n]
    pred=sorted(set(n for d,e in zip(D,D[1:]) for n in range(d+3,e-k) if 1<=n<=NM)|({1} if k==0 else set()))
    print('b',b,'k',k,'singular',iv(sing),'OK' if sing==pred else 'DIFF pred='+str(iv(pred)))
