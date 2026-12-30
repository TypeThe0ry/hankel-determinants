import sys
from flint import nmod_mat
p=(1<<61)-1
def nu(m,b):
    v=0
    while m%b==0: m//=b; v+=1
    return v
def w(m,b): return 0 if m==0 else 1+nu(m,b)
def iv(L):
    out=[]
    for n in L:
        if out and out[-1][1]==n-1: out[-1][1]=n
        else: out.append([n,n])
    return out
b=int(sys.argv[1]); NM=int(sys.argv[2])
for name,f in (('w=1+nu',lambda m:w(m,b)),('nu',lambda m:0 if m==0 else nu(m,b))):
  for k in (0,1,2,3):
    nz=[n for n in range(1,NM+1) if nmod_mat(n,n,[f(i+j+k)%p for i in range(n) for j in range(n)],p).rank()==n]
    print('b',b,name,'shift',k,'nonsingular:',iv(nz))
