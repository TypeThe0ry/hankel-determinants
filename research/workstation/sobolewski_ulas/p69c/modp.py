from flint import nmod_mat
N=300
for blk in ('11','10','101'):
    def c(m):
        s=bin(m)[2:]; L=len(blk); return sum(1 for i in range(len(s)-L+1) if s[i:i+L]==blk)
    seq=[c(m) for m in range(2*N)]
    for p in (2,3,5,7,11):
        Z=[n for n in range(1,N+1) if nmod_mat(n,n,[seq[i+j] for i in range(n) for j in range(n)],p).det()==0]
        print(blk,p,len(Z),Z[:20],flush=True)
