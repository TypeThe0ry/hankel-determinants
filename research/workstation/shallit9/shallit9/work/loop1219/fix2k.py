# single fixed tau in F_{2^k}: dead set (n<=NMAX) beyond the zone windows found by ch2.py
import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
from multiprocessing import Pool
import itertools
a=seq(1<<14); A=bytes(a)
K=int(sys.argv[1]); NMAX=int(sys.argv[2])
POL={2:0b111,3:0b1011,4:0b10011}[K]
def mulx(u):
    u<<=1
    return u^POL if u>>K else u
def matof(e):  # multiplication-by-e matrix over F2, columns = e*x^i
    cols=[]; b=e
    for i in range(K):
        cols.append(b); b=mulx(b)
    return [[(cols[j]>>i)&1 for j in range(K)] for i in range(K)]
MATS=[matof(e) for e in range(1<<K)]
def taus():
    els=list(range(1<<K))
    out=[]
    for t in itertools.permutations(els,4):
        if t[0]==0 and t[1]==1: out.append(t)   # normalise by scaling & ... (keep 0 in, value 1 next)
    return out
TAUS=taus()[:6] if K>2 else taus()
DEAD=set()
for line in open('ch2.log'):
    s=line.split('char-2 dead (P_W even): ')
    n=int(line.split()[0]); ks=eval(s[1])
    for k in ks: DEAD.add((n,k))
def row(n):
    L=2*n-1; seen={}
    for k in range(len(A)-L):
        f=A[k:k+L]
        if f not in seen: seen[f]=k
    res={}
    for ti,t in enumerate(TAUS):
        bad=[]
        for f,k in seen.items():
            if (n,k) in DEAD: continue
            rows=[]
            for i in range(n):
                for r in range(K):
                    rows.append([MATS[t[f[i+j]-1]][r][c] for j in range(n) for c in range(K)])
            if nmod_mat(n*K,n*K,[x for rw in rows for x in rw],2).rank()<n*K: bad.append(k)
        res[ti]=bad
    return n,res
if __name__=='__main__':
    tot={i:0 for i in range(len(TAUS))}; last={i:0 for i in range(len(TAUS))}
    for n,res in Pool(44).imap(row,range(1,NMAX+1)):
        for i,b in res.items():
            tot[i]+=len(b)
            if b: last[i]=n
    for i,t in enumerate(TAUS): print('F_%d tau'%(1<<K),t,'extra dead windows (n<=%d, beyond zones):'%NMAX,tot[i],'last n',last[i])
