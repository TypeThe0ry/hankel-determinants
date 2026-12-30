import sys, math
from flint import fmpz_mat
from multiprocessing import Pool
sys.argv=['x']; import allk
def facs(L):
    m=0
    while (1<<m)<L-1: m+=1
    F=set()
    for xy in allk.F2():
        w=list(xy)
        for _ in range(m): w=allk.sig(w)
        b=bytes(w)
        for r in range(1<<m): F.add(b[r:r+L])
    return sorted(F)
def H(f,n,o): return abs(int(fmpz_mat(n,n,[f[o+i+j] for i in range(n) for j in range(n)]).det()))
def job(n):
    # factor of length 2n+1 = positions k..k+2n ; H_{n+1}(k), H_n(k), H_n(k+1), H_n(k+2)
    r1=[];r2=[];r3=[];cr=[]
    for f in facs(2*n+1):
        A=H(f,n+1,0); B0=H(f,n,0); B1=H(f,n,1); B2=H(f,n,2); C=H(f,n-1,2)
        r1.append(math.log(A)-math.log(B0)); r2.append(math.log(A)-math.log(B1)); r3.append(math.log(A)-max(math.log(B0),math.log(B1),math.log(B2)))
        # cross: A*C = B0*B2 - B1^2 (up to sign conv) ; cancellation measure
        cr.append(math.log(A)+math.log(C)-math.log(max(B0*B2,B1*B1)))
    q=lambda v:(round(min(v),2),round(sorted(v)[len(v)//2],2),round(max(v),2))
    return n,len(r1),q(r1),q(r2),q(r3),q(cr),sum(1 for x in r1 if x<0)/len(r1)
if __name__=='__main__':
    print('n  #  log|H_{n+1}(k)/H_n(k)| (min,med,max) ; vs H_n(k+1) ; vs max of 3 neighbours below ; cross cancellation log|H_{n+1}H_{n-1}|/max(|H_nH_n|,H_n^2) ; frac ratio<1')
    for r in Pool(40).imap(job,[4,6,8,12,16,20,24,32,40,48,56,64,72,80]): print(*r,flush=True)
