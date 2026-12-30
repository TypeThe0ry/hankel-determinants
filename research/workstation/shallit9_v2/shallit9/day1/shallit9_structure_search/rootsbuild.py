import sys, pickle
sys.path.insert(0,'/tmp/s9/shallit9/tools')
from seq import prefix
from flint import fmpz_mat
from multiprocessing import Pool
NM=int(sys.argv[1]); N0=int(sys.argv[2])
a=prefix(110*NM+10)
def work(n):
    L=2*n-1; seen={}
    for k in range(0,len(a)-L):
        w=tuple(a[k:k+L])
        if w not in seen: seen[w]=k
    rows=[]
    for w,k in seen.items():
        D=[2*w[i+j]-5 for i in range(n) for j in range(n)]
        A=int(fmpz_mat(n,n,D).det())
        B=int(fmpz_mat(n,n,[x+1 for x in D]).det())-A
        rows.append((k,w,A,B))
    rows.sort()
    return n,rows
if __name__=='__main__':
    with Pool(3) as p:
        res=dict(p.imap_unordered(work,range(N0,NM+1)))
    pickle.dump(res,open(f'AB_{N0}_{NM}.pkl','wb'))
