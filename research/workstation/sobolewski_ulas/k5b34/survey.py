from flint import fmpq_mat, fmpz_mat
import sys
for b in (3,4):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    out=[]
    for N in range(2,200):
        if not any(inD(e) for e in range(N-2,N+2)): continue
        G=fmpq_mat(N,N,[s(i+j+1) for i in range(N) for j in range(N)]).inv()
        m=G[0,0]*G[1,1]-G[0,1]**2
        out.append('%d%s'%(N,'0' if m==0 else '+-'[m<0]))
    print('b=%d mbar signs:'%b,' '.join(out))
    # orders n with det H5 != 0 not of type N=n+2 in E
    oth=[]
    for n in range(1,190):
        if any(inD(e) for e in range(n,n+4)): continue
        d=fmpz_mat(n,n,[s(i+j+5) for i in range(n) for j in range(n)]).det()
        if d!=0: oth.append(n)
    print('b=%d nonzero det H5_n with none of n..n+3 in D:'%b,oth); sys.stdout.flush()
