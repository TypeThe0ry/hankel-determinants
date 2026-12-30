import sys; sys.path.insert(0,'.')
from h import *
import collections
from multiprocessing import Pool
a=seq(1<<12)
def v2(x):
    x=abs(int(x))
    if x==0: return 99
    return (x&-x).bit_length()-1
def row(n): return [tuple(v2(y) for y in HS(a,n,k)) for k in range(1500)]
if __name__=='__main__':
    R=Pool(40).map(row,range(1,61))
    for n,r in enumerate(R,1):
        if n<=6: print(n,'min v2(S)',min(vs for _,vs in r),'#odd S',sum(1 for _,vs in r if vs==0))
    print('n>=2: min v2(S) =',min(vs for n,r in enumerate(R,1) if n>=2 for _,vs in r))
    print('n>=2: min of v2(S)-v2(H):',min(vs-vh for n,r in enumerate(R,1) if n>=2 for vh,vs in r))
    print('cells with H odd: v2(S) distribution:',sorted(collections.Counter(min(vs,6) for n,r in enumerate(R,1) if n>=2 for vh,vs in r if vh==0).items()))
