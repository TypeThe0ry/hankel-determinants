import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
def mat_mul(A,B): return [[sum(A[i][l]*B[l][j] for l in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def classes(n,b): 
    return [[i for i in range(n) if i%b==r] for r in range(b)]
def build_X(b,j,tau,n):
    c=b-1; cl=classes(n,b); order=[i for r in range(b) for i in cl[r]]
    def blk(r,rp,ip,jp):
        a=tau+r+rp; z=ip+jp+j
        if r==0 and rp==0: return sb(z,b)+tau
        if r==0 or rp==0: return 1-c*(a==b)*w(z+1,b)
        return -c*((a==b)-(a==b+1))*w(z+1,b)-c*((a==2*b)-(a==2*b+1))*w(z+2,b)
    return [[blk(i%b,jj%b,i//b,jj//b) for jj in order] for i in order], order
bad=0;cnt=0
for b in [3,4,5]:
  for j in range(0,6):
    for tau in range(b):
      k=b*j+tau
      for n in range(1,4*b+2):
        H=Hm(k,n,n,b)
        F=[[ (1 if i==l else 0) - (1 if (i%b>=1 and l==i-1) else 0) for l in range(n)] for i in range(n)]
        Ft=[list(r) for r in zip(*F)]
        X=mat_mul(mat_mul(F,H),Ft)
        Xs,order=build_X(b,j,tau,n)
        Xp=[[X[i][l] for l in order] for i in order]
        cnt+=1
        if Xp!=Xs: bad+=1; print('ops mismatch',b,j,tau,n)
print('ops checked',cnt,'bad',bad)
