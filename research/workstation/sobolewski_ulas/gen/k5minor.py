from flint import fmpq_mat
import sys
for b in (5,6,7,8):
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
    for N in range(2,min(4*b*b,170)):
        # H1_N nonsingular iff one of N-2..N+1 in D (Thm 1.4)
        if not any(inD(e) for e in range(N-2,N+2)): continue
        H=fmpq_mat(N,N,[s(i+j+1) for i in range(N) for j in range(N)])
        G=H.inv()
        m=G[0,0]*G[1,1]-G[0,1]**2
        sg='0' if m==0 else ('+' if m>0 else '-')
        out.append('%d%s'%(N,sg))
    print('b=%d sign of 2x2 minor of H1_N^-1 (det H5_{N-2} = det H1_N * minor):'%b,' '.join(out)); sys.stdout.flush()
