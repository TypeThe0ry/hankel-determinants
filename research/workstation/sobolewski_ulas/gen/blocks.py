# Problem 6.9 exploration: Hankel matrices of block-counting sequences e_{b;u}(n) (occurrences of block u in base-b expansion)
import sys
from flint import nmod_mat
p=(1<<61)-1
def digs(n,b):
    d=[]
    while n: d.append(n%b); n//=b
    return d[::-1]
def cnt(n,b,u):
    d=digs(n,b); L=len(u)
    return sum(1 for i in range(len(d)-L+1) if d[i:i+L]==u)
def iv(L):
    out=[]
    for n in L:
        if out and out[-1][1]==n-1: out[-1][1]=n
        else: out.append([n,n])
    return out
NM=int(sys.argv[1])
for b,u in ((2,[1,1]),(2,[1,0]),(2,[1,0,1]),(2,[1,1,1]),(3,[1]),(3,[2]),(3,[1,1]),(3,[2,2]),(3,[1,2]),(4,[3]),(4,[1])):
    seq=[cnt(m,b,u) for m in range(2*NM+2)]
    nz=[n for n in range(1,NM+1) if nmod_mat(n,n,[seq[i+j]%p for i in range(n) for j in range(n)],p).rank()==n]
    print('b',b,'block',u,'nonsingular:',iv(nz))
