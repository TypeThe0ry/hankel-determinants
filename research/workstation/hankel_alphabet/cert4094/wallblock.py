"""Exact number walls of a2=c+2, a4=c+4 for shifts [i0,i0+K), orders 1..N.
row n+1[i] = (R_n[i]R_n[i+2]-R_n[i+1]^2)/R_{n-1}[i+2], R_0=1. Entry (n,i)=Hankel det order n shift i.
Per entry: A + xB = det(c+x) (linear in x): B=(r4-r2)/2, A=r2-2B."""
import sys,time,heapq
from gmpy2 import mpz,divexact
i0,K,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); tag=sys.argv[4]
CAPQ=200000; TOPK=300
L=K+2*N+4
J=i0+L+8
lam=[0]*(J+4)
for j in range(J+4):
    lam[j]=(1 if (j//2)%2==0 else -1) if j%2==0 else lam[(j-1)//2]
b=[(lam[j+1]+lam[j+2])//2 for j in range(J//2+2)]
c=[((-1)**(l//2)) if l%2==0 else ((-1)**(l//2))*b[l//2] for l in range(J)]
log=open(tag+'.log','w'); qf=open(tag+'.q.txt','w')
def fl(A,B):
    e=max(A.bit_length(),B.bit_length())-60
    return float(A>>e)/float(B>>e) if e>0 else float(A)/float(B)
def frac(A,B):
    from gmpy2 import gcd
    g=gcd(A,B); A//=g; B//=g
    if B<0: A,B=-A,-B
    return "%s/%s"%(A,B)
rows={}
for x in (2,4):
    rows[x]=( [mpz(1)]*(L), [mpz(c[i0+i]+x) for i in range(L-2)] )
nq=0; top=[]; t0=time.time(); nbig=0; nzero=0
for n in range(1,N+1):
    r2=rows[2][1]; r4=rows[4][1]
    for i in range(K):
        u=r2[i]; v=r4[i]
        if u==0 or v==0:
            log.write("ZERO %d %d %s %s\n"%(n,i0+i,u==0,v==0)); nzero+=1; continue
        B=divexact(v-u,2); A=u-2*B
        if B==0: continue
        aA=abs(A); aB=abs(B)
        if aA>aB:
            log.write("BIG %d %d %s\n"%(n,i0+i,frac(-A,B))); nbig+=1
        if n>=99 and 4*aA>aB:
            nq+=1
            if nq<=CAPQ: qf.write("%d %d %.10g\n"%(n,i0+i,fl(-A,B)))
        if n>=2047 and aA.bit_length()+12>=aB.bit_length():
            r=fl(-A,B); key=abs(r)
            if len(top)<TOPK: heapq.heappush(top,(key,n,i0+i,r))
            elif key>top[0][0]: heapq.heapreplace(top,(key,n,i0+i,r))
    if n==N: break
    if nzero: log.write("STOP zero at order %d\n"%n); break
    for x in (2,4):
        rm,r=rows[x]
        new=[divexact(a*cc-bb*bb,d) for a,bb,cc,d in zip(r,r[1:],r[2:],rm[2:])]
        rows[x]=(r,new)
    if n%100==0:
        log.write("PROG n=%d t=%.0fs bits=%d\n"%(n,time.time()-t0,rows[2][1][0].bit_length())); log.flush(); qf.flush()
log.write("DONE i0=%d K=%d N=%d nbig=%d nzero=%d nq=%d t=%.0fs\n"%(i0,K,N,nbig,nzero,nq,time.time()-t0))
for key,n,i,r in sorted(top,reverse=True): log.write("TOP %d %d %.10g\n"%(n,i,r))
log.close(); qf.close()
