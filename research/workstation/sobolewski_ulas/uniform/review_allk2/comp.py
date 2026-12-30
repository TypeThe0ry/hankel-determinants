# Exact computation of D,S,G (valuation matrices W^{(t)}) and h,T,gamma (H^{(k)}) in base 3.
# Usage: python comp.py KMAX NMAX out.pkl   (uses 4 worker processes)
import sys, pickle
from multiprocessing import Pool
import flint
def nu3(z):
    v=0
    while z%3==0: z//=3; v+=1
    return v
def w(z): return 1+nu3(z)
def s3(z):
    s=0
    while z: s+=z%3; z//=3
    return s
def det(rows):
    if not rows: return 1
    return int(flint.fmpz_mat(rows).det())
def stats(f, NMAX):
    # f(i,j) entry function. returns lists D[n], S[n], G[n] for n=0..NMAX
    D=[];S=[];G=[]
    for n in range(NMAX+1):
        M=[[f(i,j) for j in range(n)] for i in range(n)]
        d=det(M)
        dU=det([[x+1 for x in r] for r in M])
        D.append(d); S.append(dU-d)
        B=[[f(i,j) for j in range(n)]+[1] for i in range(n+1)]
        G.append(det(B))
    return D,S,G
def workW(t_N):
    t,N=t_N
    return ('W',t,stats(lambda i,j: w(i+j+t+1),N))
def workH(k_N):
    k,N=k_N
    return ('H',k,stats(lambda i,j: s3(i+j+k),N))
if __name__=='__main__':
    KMAX=int(sys.argv[1]); NMAX=int(sys.argv[2]); out=sys.argv[3]
    jobs=[(t,NMAX+1) for t in range(KMAX+1)]
    res={'W':{}, 'H':{}}
    with Pool(4) as p:
        for kind,t,st in p.imap_unordered(workW,jobs): res[kind][t]=st
        for kind,t,st in p.imap_unordered(workH,jobs): res[kind][t]=st
    pickle.dump(res,open(out,'wb'))
    print('done')
