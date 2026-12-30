import sys
from flint import fmpz_mat
from fractions import Fraction as F
from multiprocessing import Pool
import collections, math
sys.argv=['x']; import allk
def job(n):
    L=2*n-1; m=0
    while (1<<m)<L-1: m+=1
    facs=set()
    for xy in allk.F2():
        w=list(xy)
        for _ in range(m): w=allk.sig(w)
        b=bytes(w)
        for r in range(1<<m): facs.add(b[r:r+L])
    out=[]; mn=None
    for f in sorted(facs):
        H=int(fmpz_mat(n,n,[f[i+j] for i in range(n) for j in range(n)]).det())
        S=int(fmpz_mat(n,n,[f[i+j]+1 for i in range(n) for j in range(n)]).det())-H
        if S!=0:
            t=F(-H,S)
            if t.denominator==1: out.append(int(t))
        elif H==0: out.append('all')
        if mn is None or abs(H)<mn: mn=abs(H)
    return n,len(facs),sorted(out,key=str),mn
if __name__=='__main__':
    for n,c,o,mn in Pool(8).imap(job,range(1,81)):
        print(n,c,'integer roots t (a+t has a zero of order n):',o,' min|H|=%s'%(mn if mn<10**9 else '%.3g'%mn),flush=True)
